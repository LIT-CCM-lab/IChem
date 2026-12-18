#!/usr/bin/env python3
"""UML diagrams of IChem, generated from the code.

- modules.svg: module dependency graph, from the #include lines of the source
  tree. An edge A -> B means that files of A include headers of B; its label
  is the number of such includes (umbrella headers outside modules, such as
  ichemo.h, are followed; includes in "#ifdef ICHEM_DEBUG" blocks are not
  counted). Modules are ordered in layers, users first, with
  the fewest includes pointing backwards; those backward edges, which make
  the dependency cycles, are red.
- classes_<Module>.svg: classes and structs of a module, from the doxygen XML
  output: inheritance (hollow triangle), members held by value or in a
  container (filled diamond on the owner side), members held by pointer,
  reference, span or shared pointer (open arrow). Classes of other modules
  used by the module are grey. The classes of the IChem 6 modules are drawn
  with their members (UML: + public, # protected, - private; static
  underlined, abstract in italics; private methods left out) and the enums of
  the module; hovering a member shows its description.
- classes_<Module>.html (IChem 6 modules): the diagram and a reference of its
  classes, members, enums and functions with their descriptions (the doxygen
  brief, else the first sentence of the detailed description).
- .mmd files: the same diagrams as Mermaid text; modules.md: one table row
  per module (files, lines, classes, dependencies).

Usage: uml.py --source <IChem>/source --xml <doxygen xml dir> --out <dir>
              [--dot <dot executable>] [--members]
       uml.py --source <IChem>/source --xml <doxygen xml dir> --undocumented
       uml.py --source <IChem>/source --check <build>/module_depends.txt
--members also lists the fields and public methods in the legacy class boxes.
--undocumented lists what the diagrams and references of the IChem 6 modules
show without a description; it returns 1 when there is any.
The check mode (test module_layers) fails when a module includes headers of
a module it does not declare (DEPENDS in CMakeLists.txt), or when the
declared dependencies form a cycle.
Only the Python standard library and Graphviz dot are needed.
"""

import argparse
import collections
import html
import os
import re
import subprocess
import sys
import xml.etree.ElementTree as ET

# Modules of IChem 5 (the legacy code); the others are the IChem 6 ones
LEGACY = {"ICMole", "ICPars", "ICCalcs", "ICSVM", "ICTools"}
LEGACY_COLOUR, NEW_COLOUR, OTHER_COLOUR = "#f6d8ae", "#b9d7f0", "#e4e4e4"

INCLUDE = re.compile(r'^\s*#\s*include\s*"([^"]+)"')


################################################################################
#################################### MODULES ###################################
################################################################################

def module_of(path, source):
    """Module of a file of the source tree, None for the files outside modules"""
    parts = os.path.relpath(path, source).split(os.sep)
    if parts[0] in ("headers", "sources") and len(parts) > 2:
        return parts[1]
    if parts[0] == "bindings":
        return "python"
    if parts[0] == "main.cpp":
        return "main"
    return None


def source_files(source):
    for root, dirs, files in os.walk(source):
        dirs[:] = sorted(d for d in dirs if os.path.join(root, d) != os.path.join(source, "external"))
        for name in sorted(files):
            if name.endswith((".h", ".hpp", ".cpp")):
                yield os.path.join(root, name)


def resolve(include, including, source):
    """File of an include: next to the including file, else from the source root"""
    for base in (os.path.dirname(including), source):
        path = os.path.normpath(os.path.join(base, include))
        if os.path.isfile(path):
            return path
    return None


def included(lines):
    """Files included by these lines, except in "#ifdef ICHEM_DEBUG" blocks (debug builds only)"""
    debug = []  # one entry per open conditional: whether the current branch is a debug one
    for line in lines:
        directive = line.strip()
        if directive.startswith("#if"):
            debug.append(directive.split()[:2] == ["#ifdef", "ICHEM_DEBUG"])
        elif directive.startswith("#else") and debug:
            debug[-1] = False
        elif directive.startswith("#endif") and debug:
            debug.pop()
        elif not any(debug):
            m = INCLUDE.match(line)
            if m:
                yield m.group(1)


def module_graph(source):
    """Files and lines per module, and include counts between modules"""
    includes = {}
    stats = collections.defaultdict(lambda: [0, 0])
    for path in source_files(source):
        with open(path, errors="replace") as f:
            lines = f.readlines()
        targets = [resolve(i, path, source) for i in included(lines)]
        includes[path] = [t for t in targets if t is not None]
        module = module_of(path, source)
        if module is not None:
            stats[module][0] += 1
            stats[module][1] += len(lines)

    # Files outside modules (ichemo.h) are transparent: their includes count
    def modules_reached(path, seen):
        for target in includes.get(path, []):
            module = module_of(target, source)
            if module is not None:
                yield module
            elif target not in seen:
                seen.add(target)
                yield from modules_reached(target, seen)

    edges = collections.Counter()
    for path in includes:
        module = module_of(path, source)
        if module is None:
            continue
        for target in modules_reached(path, set()):
            if target != module:
                edges[(module, target)] += 1
    return stats, edges


def layer_order(nodes, edges):
    """Order of the modules, users first, that leaves the fewest includes
    pointing backwards (greedy feedback arc set of Eades, Lin and Smyth,
    weighted by the include counts). The edges pointing backwards are those
    to remove for the modules to form layers without cycles."""
    remaining, left, right = set(nodes), [], []
    weight = lambda v, outgoing: sum(n for (a, b), n in edges.items()
                                     if (a if outgoing else b) == v and (b if outgoing else a) in remaining)
    while remaining:
        changed = True
        while changed:
            changed = False
            for v in sorted(remaining):
                if weight(v, True) == 0:
                    right.insert(0, v)
                elif weight(v, False) == 0:
                    left.append(v)
                else:
                    continue
                remaining.discard(v)
                changed = True
        if remaining:
            v = max(sorted(remaining), key=lambda v: weight(v, True) - weight(v, False))
            left.append(v)
            remaining.discard(v)
    return left + right


def colour(module):
    if module in LEGACY:
        return LEGACY_COLOUR
    return OTHER_COLOUR if module in ("main", "python") else NEW_COLOUR


def write_module_graph(stats, edges, classes, out, dot):
    nodes = set(stats) | {m for e in edges for m in e}
    order = layer_order(nodes, edges)
    rank = {m: i for i, m in enumerate(order)}
    backwards = lambda a, b: rank[b] < rank[a]
    count = collections.Counter(c.module for c in classes.values())

    lines = ["digraph modules {", '  rankdir=TB; nodesep=0.4; ranksep=0.6;',
             '  node [shape=box, style="rounded,filled", fontname="Helvetica", fontsize=11];',
             '  edge [fontname="Helvetica", fontsize=9, color="#555555", fontcolor="#555555"];']
    for m in sorted(nodes):
        files, n = stats.get(m, (0, 0))
        label = f"{m}\\n{files} files, {n} lines\\n{count[m]} classes"
        lines.append(f'  "{m}" [label="{label}", fillcolor="{colour(m)}"];')
    for (a, b), n in sorted(edges.items()):
        attributes = f'label="{n}", penwidth={1 + min(n, 30) / 10:.1f}'
        if backwards(a, b):
            attributes += ', color="#c62828", fontcolor="#c62828", constraint=false'
        lines.append(f'  "{a}" -> "{b}" [{attributes}];')
    lines.append("}")
    render(out, "modules", "\n".join(lines), dot)

    mermaid = ["flowchart TB"]
    for m in sorted(nodes):
        mermaid.append(f'  {m}["{m}"]')
    red = []
    for i, ((a, b), n) in enumerate(sorted(edges.items())):
        mermaid.append(f"  {a} -->|{n}| {b}")
        if backwards(a, b):
            red.append(str(i))
    if red:
        mermaid.append(f"  linkStyle {','.join(red)} stroke:#c62828,color:#c62828")
    mermaid.append(f"  classDef legacy fill:{LEGACY_COLOUR},stroke:#999")
    mermaid.append(f"  classDef new fill:{NEW_COLOUR},stroke:#999")
    mermaid.append(f"  class {','.join(sorted(m for m in nodes if m in LEGACY))} legacy")
    new = sorted(m for m in nodes if m not in LEGACY and m not in ("main", "python"))
    if new:
        mermaid.append(f"  class {','.join(new)} new")
    write(out, "modules.mmd", "\n".join(mermaid) + "\n")

    used_by = collections.defaultdict(list)
    for (a, b) in edges:
        used_by[b].append(a)
    table = ["| Module | Generation | Files | Lines | Classes | Depends on | Used by |",
             "|---|---|---:|---:|---:|---|---|"]
    for m in sorted(nodes):
        files, n = stats.get(m, (0, 0))
        generation = "legacy" if m in LEGACY else ("entry point" if m in ("main", "python") else "IChem 6")
        depends = ", ".join(f"{b} ({k})" for (a, b), k in sorted(edges.items()) if a == m)
        table.append(f"| {m} | {generation} | {files} | {n} | {count[m]} | {depends} | {', '.join(sorted(used_by[m]))} |")
    feedback = sorted(((a, b, n) for (a, b), n in edges.items() if backwards(a, b)), key=lambda e: -e[2])
    table.append("")
    table.append("Layer order (users first): " + " > ".join(order))
    table.append("")
    table.append("Includes against this order (they make the dependency cycles): "
                 + (", ".join(f"{a} -> {b} ({n})" for a, b, n in feedback) or "none"))
    write(out, "modules.md", "\n".join(table) + "\n")
    return order, feedback


################################################################################
#################################### CLASSES ###################################
################################################################################

class Member:
    """A field, method, enum or function, with what the diagrams and references show"""
    def __init__(self, element, source):
        self.id = element.get("id")
        self.kind = element.get("kind")  # variable, function, enum, typedef, friend...
        self.prot = element.get("prot", "public")
        self.static = element.get("static") == "yes"
        self.virt = element.get("virt", "non-virtual")
        self.name = text(element.find("name"))
        self.type = text(element.find("type"))
        self.args = text(element.find("argsstring"))
        self.initializer = text(element.find("initializer"))
        self.params = [(text(p.find("type")), text(p.find("declname"))) for p in element.findall("param")]
        self.brief = description(element)
        self.reimplements = [r.get("refid") for r in element.findall("reimplements")]
        type_element = element.find("type")
        self.type_refs = [r.get("refid") for r in type_element.iter("ref")] if type_element is not None else []
        self.values = [(v.get("id"), text(v.find("name")), text(v.find("initializer")), description(v))
                       for v in element.findall("enumvalue")]
        # Declaration (header) rather than definition
        location = element.find("location")
        self.path, self.line = "", 0
        if location is not None:
            self.path = location.get("declfile") or location.get("file", "")
            self.line = int(location.get("declline") or location.get("line") or 0)
            if self.path and not os.path.isabs(self.path):
                self.path = os.path.join(os.path.dirname(source), self.path)

    def shown(self, class_name):
        """Whether a method appears in the diagram and the reference: public or protected,
        no destructor, deleted or defaulted function, no constructor without parameters"""
        if self.prot not in ("public", "protected") or self.name.startswith("~"):
            return False
        if re.search(r"=\s*(delete|default)", self.args):
            return False
        return not (self.name == class_name and not self.params)


class Klass:
    def __init__(self, refid, name, kind, module):
        self.refid, self.name, self.kind, self.module = refid, name, kind, module
        self.bases = []      # refids
        self.members = []    # (target refid, "composition" | "association", many)
        self.fields = []     # "name : type"
        self.methods = []    # "name(args)"
        # Detailed view (IChem 6 modules)
        self.brief = ""
        self.path, self.line = "", 0
        self.template = ""          # "<T, N>"
        self.variables = []         # Member, every visibility
        self.functions = []         # Member, shown ones
        self.private_functions = 0
        self.enums = []             # nested enums, Member
        self.abstract = False


VIEW = re.compile(r"\*|&|shared_ptr|weak_ptr|\bspan\b|string_view|reference_wrapper")
MANY = re.compile(r"vector|array|\bspan\b|list|deque|map|set|IndexTable")
VISIBILITY = {"public": "+", "protected": "#", "private": "-", "package": "~"}


def text(element):
    return "".join(element.itertext()).strip() if element is not None else ""


def paragraph_text(element):
    """Text of a paragraph without its parameter lists, sections and code"""
    if element.tag in ("parameterlist", "simplesect", "programlisting", "xrefsect"):
        return element.tail or ""
    parts = [element.text or ""]
    for child in element:
        parts.append(paragraph_text(child))
    parts.append(element.tail or "")
    return "".join(parts)


def description(element):
    """The doxygen brief, else the first sentence of the detailed description,
    without final period (doxygen adds one to some briefs)"""
    brief = " ".join(text(element.find("briefdescription")).split())
    if not brief:
        detailed = element.find("detaileddescription")
        para = detailed.find("para") if detailed is not None else None
        if para is None:
            return ""
        words = " ".join(paragraph_text(para).split())
        brief = re.split(r"(?<=[a-z0-9)\]][.!?])\s+(?=[A-Z])", words, maxsplit=1)[0].strip()
    return brief[:-1] if brief.endswith(".") and not brief.endswith("..") else brief


def absolute(path, source):
    return path if os.path.isabs(path) else os.path.join(os.path.dirname(source), path)


def read_classes(xml, source):
    index = ET.parse(os.path.join(xml, "index.xml")).getroot()
    classes = {}
    for compound in index.findall("compound"):
        if compound.get("kind") not in ("class", "struct"):
            continue
        refid = compound.get("refid")
        definition = ET.parse(os.path.join(xml, refid + ".xml")).getroot().find("compounddef")
        location = definition.find("location")
        if location is None:
            continue
        path = absolute(location.get("file", ""), source)
        module = module_of(path, source)
        if module is None:
            continue
        klass = Klass(refid, text(definition.find("compoundname")), compound.get("kind"), module)
        klass.bases = [b.get("refid") for b in definition.findall("basecompoundref") if b.get("refid")]
        klass.brief = description(definition)
        klass.path, klass.line = path, int(location.get("line") or 0)
        templates = definition.find("templateparamlist")
        if templates is not None:
            names = [text(p.find("declname")) or re.sub(r"^(class|typename)\s+", "", text(p.find("type")))
                     for p in templates.findall("param")]
            klass.template = "<" + ", ".join(names) + ">"
        own_name = klass.name.split("::")[-1]
        for member in definition.iter("memberdef"):
            kind = member.get("kind")
            if kind == "variable" and member.get("static") != "yes":
                type_element = member.find("type")
                type_text = text(type_element)
                klass.fields.append(f"{text(member.find('name'))} : {type_text}")
                relation = "association" if VIEW.search(type_text) else "composition"
                many = bool(MANY.search(type_text))
                for ref in type_element.iter("ref") if type_element is not None else []:
                    if ref.get("kindref") == "compound":
                        klass.members.append((ref.get("refid"), relation, many))
            elif kind == "function" and member.get("prot") == "public":
                klass.methods.append(text(member.find("name")) + "()")
            # Detailed view
            if kind == "variable":
                klass.variables.append(Member(member, source))
            elif kind == "function":
                m = Member(member, source)
                klass.abstract |= m.virt == "pure-virtual"
                if m.shown(own_name):
                    klass.functions.append(m)
                elif m.prot == "private":
                    klass.private_functions += 1
            elif kind == "enum":
                klass.enums.append(Member(member, source))
        for members in (klass.variables, klass.functions):
            members.sort(key=lambda m: m.line)
        classes[refid] = klass
    inherit_briefs(classes)
    return classes


def inherit_briefs(classes):
    """An undocumented override has the description of the function it overrides"""
    briefs = {m.id: m for c in classes.values() for m in c.functions}
    for c in classes.values():
        for m in c.functions:
            seen = set()
            base = m
            while not m.brief and base.reimplements and base.id not in seen:
                seen.add(base.id)
                base = briefs.get(base.reimplements[0])
                if base is None:
                    break
                m.brief = base.brief


class Namespaces:
    """Enums, constants and functions declared in the headers of each module"""
    def __init__(self):
        self.enums = collections.defaultdict(list)
        self.functions = collections.defaultdict(list)
        self.constants = collections.defaultdict(list)


def read_namespaces(xml, source):
    index = ET.parse(os.path.join(xml, "index.xml")).getroot()
    found, seen = Namespaces(), set()
    for compound in index.findall("compound"):
        if compound.get("kind") != "namespace":
            continue
        definition = ET.parse(os.path.join(xml, compound.get("refid") + ".xml")).getroot().find("compounddef")
        if "@" in text(definition.find("compoundname")):  # anonymous namespace
            continue
        namespace = text(definition.find("compoundname"))
        for element in definition.iter("memberdef"):
            member = Member(element, source)
            if member.id in seen or not member.path.endswith((".h", ".hpp")):
                continue
            module = module_of(member.path, source)
            if module is None:
                continue
            seen.add(member.id)
            member.namespace = namespace
            if member.kind == "enum":
                found.enums[module].append(member)
            elif member.kind == "function":
                found.functions[module].append(member)
            elif member.kind == "variable":
                found.constants[module].append(member)
    for table in (found.enums, found.functions, found.constants):
        for members in table.values():
            members.sort(key=lambda m: (m.path, m.line))
    return found


def short_name(klass):
    """Name without the namespace of its module (ICCore::Topology: Topology)"""
    prefix = klass.module + "::"
    return klass.name[len(prefix):] if klass.name.startswith(prefix) else klass.name


def node_id(refid):
    return re.sub(r"\W", "_", refid)


def uml_label(klass, members, limit=12):
    title = html.escape(short_name(klass))
    if not members:
        return f'<<b>{title}</b>>'
    def rows(items):
        shown = [html.escape(i) for i in items[:limit]]
        if len(items) > limit:
            shown.append(f"... {len(items) - limit} more")
        return "<br align='left'/>".join(shown) + "<br align='left'/>" if shown else " "
    return (f'<<table border="0" cellborder="1" cellspacing="0" cellpadding="3">'
            f'<tr><td><b>{title}</b></td></tr><tr><td align="left">{rows(klass.fields)}</td></tr>'
            f'<tr><td align="left">{rows(sorted(set(klass.methods)))}</td></tr></table>>')


############################### DETAILED VIEW ##################################

def tidy(cpp):
    """C++ text of doxygen with the usual spacing ("std::span<const T>", "T& name")"""
    cpp = " ".join(cpp.split())
    cpp = re.sub(r"<\s+", "<", cpp)
    cpp = re.sub(r"\s+>", ">", cpp)
    cpp = re.sub(r"\s+([&*]+)\s*(?=[\w(])", r"\1 ", cpp)  # "T &name", "T & f()": "T& name"
    return cpp


def simple_type(cpp):
    """Type as the diagrams show it: no namespaces, const or references"""
    cpp = re.sub(r"\b(?:std|IC[A-Za-z]+)::", "", tidy(cpp))
    cpp = re.sub(r"\b(const|constexpr|inline|virtual|explicit|static|mutable)\b\s*", "", cpp)
    cpp = cpp.replace("&", "")
    return " ".join(cpp.split()).replace(" *", "*").replace("< ", "<").replace(" >", ">")


def elide(s, limit):
    return s if len(s) <= limit else s[:limit - 1] + "…"


def signature(member, owner=""):
    """C++ declaration of a member, for the references and the tooltips"""
    parts = []
    if member.static and member.kind in ("function", "variable"):
        parts.append("static")
    if member.virt in ("virtual", "pure-virtual"):
        parts.append("virtual")
    if member.type:
        parts.append(member.type)
    parts.append(member.name + member.args)
    declaration = tidy(" ".join(parts))
    if member.kind == "variable" and member.initializer:
        declaration += " " + tidy(member.initializer)
    return declaration


def uml_member(member, class_name):
    """UML text of a field or method: "+ name : Type", "+ name(a: A) : R" """
    sign = VISIBILITY.get(member.prot, "+")
    if member.kind == "variable":
        return f"{sign} {member.name} : {elide(simple_type(member.type), 44)}"
    result = simple_type(member.type)
    tail = f" : {elide(result, 30)}" if result and member.name != class_name else ""
    params = ", ".join(f"{name}: {simple_type(t)}" if name else simple_type(t) for t, name in member.params)
    text_ = f"{sign} {member.name}({params}){tail}"
    if len(text_) > 72:
        text_ = f"{sign} {member.name}({', '.join(name or simple_type(t) for t, name in member.params)}){tail}"
    if len(text_) > 72:
        text_ = f"{sign} {member.name}(…){tail}"
    return text_


def attribute(s):
    return html.escape(s, quote=True).replace("\n", "&#10;")


def row(content, href, tooltip, style=None):
    content = html.escape(content)
    if style == "static":
        content = f"<U>{content}</U>"
    elif style == "abstract":
        content = f"<I>{content}</I>"
    return (f'<TR><TD ALIGN="LEFT" HREF="#{href}" TOOLTIP="{attribute(tooltip)}">'
            f'<FONT POINT-SIZE="9">{content}</FONT></TD></TR>')


def anchor(refid):
    return "m-" + node_id(refid)


def detailed_label(klass):
    name = short_name(klass) + klass.template
    stereotype = "«abstract»" if klass.abstract else ("«struct»" if klass.kind == "struct" else "")
    title = f'<B>{html.escape(name)}</B>'
    if stereotype:
        title = f'<FONT POINT-SIZE="8">{stereotype}</FONT><BR/>' + (f"<I>{title}</I>" if klass.abstract else title)
    own_name = klass.name.split("::")[-1]
    rows = [f'<TR><TD HREF="#cls-{node_id(klass.refid)}" TOOLTIP="{attribute(klass.brief or name)}">{title}</TD></TR>',
            "<HR/>"]
    fields = [row(uml_member(m, own_name), anchor(m.id), f"{signature(m)}\n{m.brief}",
                  "static" if m.static else None) for m in klass.variables]
    rows += fields or ['<TR><TD> </TD></TR>']
    rows.append("<HR/>")
    methods = [row(uml_member(m, own_name), anchor(m.id), f"{signature(m)}\n{m.brief}",
                   "static" if m.static else ("abstract" if m.virt == "pure-virtual" else None))
               for m in klass.functions]
    if klass.private_functions:
        methods.append(f'<TR><TD ALIGN="LEFT"><FONT POINT-SIZE="8" COLOR="#777777">'
                       f'- {klass.private_functions} private method{"s" if klass.private_functions > 1 else ""}'
                       f'</FONT></TD></TR>')
    rows += methods or ['<TR><TD> </TD></TR>']
    return ('<<TABLE BORDER="1" CELLBORDER="0" CELLSPACING="0" CELLPADDING="2" COLOR="#666666">'
            + "".join(rows) + "</TABLE>>")


def enum_label(enum, name):
    rows = [f'<TR><TD HREF="#cls-{node_id(enum.id)}" TOOLTIP="{attribute(enum.brief or name)}">'
            f'<FONT POINT-SIZE="8">«enumeration»</FONT><BR/><B>{html.escape(name)}</B></TD></TR>', "<HR/>"]
    rows += [row(value, anchor(vid), f"{value}\n{brief}") for vid, value, _, brief in enum.values] \
        or ['<TR><TD> </TD></TR>']
    return ('<<TABLE BORDER="1" CELLBORDER="0" CELLSPACING="0" CELLPADDING="2" COLOR="#666666">'
            + "".join(rows) + "</TABLE>>")


def module_enums(module, classes, namespaces):
    """(enum, displayed name, owner class refid or None) of a module"""
    enums = [(e, e.name, None) for e in namespaces.enums.get(module, [])]
    for c in sorted((c for c in classes.values() if c.module == module), key=lambda c: c.name):
        enums += [(e, f"{short_name(c)}::{e.name}", c.refid) for e in c.enums]
    return enums


def write_class_diagram(module, classes, namespaces, source, out, dot, members):
    own = [c for c in classes.values() if c.module == module]
    if not own:
        return 0
    detailed = module not in LEGACY
    edges = []
    for c in own:
        for base in c.bases:
            if base in classes:
                edges.append((c.refid, base, "inheritance", False))
        seen = set()
        for target, relation, many in c.members:
            if target in classes and target != c.refid and (target, relation) not in seen:
                seen.add((target, relation))
                edges.append((c.refid, target, relation, many))
    external = sorted({b for _, b, _, _ in edges if classes[b].module != module})

    # Enums of the module (detailed view): linked to the fields of their type and to their class
    enums = module_enums(module, classes, namespaces) if detailed else []
    enum_ids = {e.id for e, _, _ in enums}
    enum_edges = []
    for c in own if detailed else []:
        targets = sorted({ref for m in c.variables for ref in m.type_refs if ref in enum_ids})
        enum_edges += [(c.refid, ref, "composition") for ref in targets]
    for e, _, owner in enums:
        if owner is not None and (owner, e.id, "composition") not in enum_edges:
            enum_edges.append((owner, e.id, "nested"))

    if detailed:
        shape, label = "plain", lambda c: detailed_label(c)
    else:
        shape, label = ("plaintext" if members else "box"), lambda c: uml_label(c, members)
    lines = [f'digraph "{module}" {{', "  rankdir=BT; nodesep=0.3; ranksep=0.5;",
             f'  node [shape={shape}, fontname="Helvetica", fontsize=10, style=filled, fillcolor="{colour(module)}"];',
             '  edge [fontname="Helvetica", fontsize=8];']
    related = {a for a, _, _, _ in edges} | {b for _, b, _, _ in edges} \
        | {a for a, _, _ in enum_edges} | {b for _, b, _ in enum_edges}
    for c in sorted(own, key=lambda c: c.name):
        if c.refid in related:
            lines.append(f"  {node_id(c.refid)} [label={label(c)}];")
    for e, name, _ in enums:
        if e.id in related:
            lines.append(f'  {node_id(e.id)} [label={enum_label(e, name)}, fillcolor="#eef3e2"];')
    # Classes and enums without relation: a grid, apart
    alone = [(c.refid, label(c), None) for c in sorted(own, key=lambda c: c.name) if c.refid not in related]
    alone += [(e.id, enum_label(e, name), "#eef3e2") for e, name, _ in enums if e.id not in related]
    if alone:
        lines.append('  subgraph cluster_alone { label="No relation in the module"; style=dashed; color="#999999"; '
                     'fontname="Helvetica"; fontsize=9;')
        rows = [alone[i:i + 5] for i in range(0, len(alone), 5)]
        for row_ in rows:
            for refid, text_, fill in row_:
                extra = f', fillcolor="{fill}"' if fill else ""
                lines.append(f"    {node_id(refid)} [label={text_}{extra}];")
            lines.append("    { rank=same; " + " ".join(node_id(refid) for refid, _, _ in row_) + " }")
        for upper, lower in zip(rows[1:], rows):
            lines.append(f"    {node_id(lower[0][0])} -> {node_id(upper[0][0])} [style=invis];")
        lines.append("  }")
    for refid in external:
        c = classes[refid]
        lines.append(f'  {node_id(refid)} [shape=box, label="{c.module}\\n{short_name(c)}", '
                     f'fillcolor="{OTHER_COLOUR}", fontcolor="#555555"];')
    for a, b, relation, many in edges:
        if relation == "inheritance":
            attributes = "arrowhead=empty"
        elif relation == "composition":
            attributes = "dir=back, arrowtail=diamond"  # the diamond on the owner side
        else:
            attributes = "arrowhead=vee, style=dashed"
        if many:
            attributes += ', headlabel="*"'
        lines.append(f"  {node_id(a)} -> {node_id(b)} [{attributes}];")
    for a, b, relation in enum_edges:
        attributes = "dir=back, arrowtail=diamond" if relation == "composition" else \
            'dir=back, arrowtail=odot, style=dotted'  # nested enum: circle on the class side
        lines.append(f"  {node_id(a)} -> {node_id(b)} [{attributes}];")
    lines.append("}")
    render(out, f"classes_{module}", "\n".join(lines), dot)

    mermaid = ["classDiagram"]
    for c in sorted(own, key=lambda c: c.name):
        mermaid.append(f'  class {node_id(c.refid)}["{short_name(c)}"]')
    for refid in external:
        mermaid.append(f'  class {node_id(refid)}["{classes[refid].module}::{short_name(classes[refid])}"]')
    for a, b, relation, many in edges:
        arrow = {"inheritance": "--|>", "composition": "*--", "association": "..>"}[relation]
        mermaid.append(f"  {node_id(a)} {arrow} {node_id(b)}")
    write(out, f"classes_{module}.mmd", "\n".join(mermaid) + "\n")
    if detailed:
        write_reference(module, classes, namespaces, source, out)
    return len(own)


################################# REFERENCES ###################################

REFERENCE_STYLE = """
body { font: 14px/1.5 Helvetica, Arial, sans-serif; margin: 2em; color: #17202b; }
code { font: 12px/1.4 Menlo, Consolas, monospace; }
.diagram { overflow-x: auto; border: 1px solid #d8dee5; padding: 8px; background: #fff; }
details { border-top: 1px solid #d8dee5; padding: 6px 0; }
summary { cursor: pointer; }
summary .kind { color: #586473; font-size: 12px; margin: 0 6px; }
.meta { color: #586473; font-size: 12px; margin: 4px 0 6px 18px; }
table { border-collapse: collapse; margin: 0 0 8px 18px; }
td, th { text-align: left; vertical-align: top; padding: 2px 10px 2px 0; border-bottom: 1px solid #eef1f4; }
td.vis { color: #586473; font-family: Menlo, Consolas, monospace; }
:target { background: #fff6d6; }
"""

OPEN_TARGET = """
function openTarget() {
  var id = decodeURIComponent(location.hash.slice(1));
  var el = id && document.getElementById(id);
  if (!el) return;
  for (var d = el.closest('details'); d; d = d.parentElement && d.parentElement.closest('details')) d.open = true;
  el.scrollIntoView({block: 'center'});
}
window.addEventListener('hashchange', openTarget);
openTarget();
"""


def relative(path, source):
    return os.path.relpath(path, os.path.dirname(source)) if path else ""


def member_rows(members):
    rows = []
    for m in members:
        rows.append(f'<tr id="{anchor(m.id)}"><td class="vis">{VISIBILITY.get(m.prot, "+")}</td>'
                    f'<td><code>{html.escape(signature(m))}</code></td><td>{html.escape(m.brief)}</td></tr>')
    return rows


def reference_html(module, classes, namespaces, source):
    """Reference of a module: classes, enums, functions and constants with their descriptions"""
    parts = []
    for c in sorted((c for c in classes.values() if c.module == module), key=lambda c: c.name):
        kind = "abstract class" if c.abstract else c.kind
        bases = ", ".join(html.escape(short_name(classes[b])) for b in c.bases if b in classes)
        names = " ".join([short_name(c)] + [m.name for m in c.variables + c.functions])
        meta = relative(c.path, source) + (f" · bases: {bases}" if bases else "")
        if c.private_functions:
            meta += f" · {c.private_functions} private method{'s' if c.private_functions > 1 else ''} not listed"
        parts.append(f'<details class="cls" id="cls-{node_id(c.refid)}" data-names="{attribute(names.lower())}">'
                     f'<summary><code><b>{html.escape(short_name(c) + c.template)}</b></code>'
                     f'<span class="kind">{kind}</span>{html.escape(c.brief)}</summary>'
                     f'<p class="meta">{html.escape(meta)}</p>')
        rows = member_rows(c.variables + c.functions)
        if rows:
            parts.append("<table><tbody>" + "".join(rows) + "</tbody></table>")
        parts.append("</details>")
    for e, name, _ in module_enums(module, classes, namespaces):
        values = "".join(f'<tr id="{anchor(vid)}"><td><code>{html.escape(value)}'
                         f'{html.escape(" " + tidy(init) if init else "")}</code></td><td>{html.escape(brief)}</td></tr>'
                         for vid, value, init, brief in e.values)
        names = " ".join([name] + [value for _, value, _, _ in e.values])
        parts.append(f'<details class="cls" id="cls-{node_id(e.id)}" data-names="{attribute(names.lower())}">'
                     f'<summary><code><b>{html.escape(name)}</b></code><span class="kind">enum</span>'
                     f'{html.escape(e.brief)}</summary><p class="meta">{html.escape(relative(e.path, source))}</p>'
                     f'<table><tbody>{values}</tbody></table></details>')
    for title, members in (("Functions", namespaces.functions.get(module, [])),
                           ("Constants", namespaces.constants.get(module, []))):
        if not members:
            continue
        names = " ".join(m.name for m in members)
        rows = "".join(f'<tr id="{anchor(m.id)}"><td><code>{html.escape(signature(m))}</code></td>'
                       f'<td>{html.escape(m.brief)}</td><td class="vis">{html.escape(os.path.basename(m.path))}</td></tr>'
                       for m in members)
        parts.append(f'<details class="cls" data-names="{attribute(names.lower())}"><summary><b>{title}</b>'
                     f'<span class="kind">{len(members)}, namespace level</span></summary>'
                     f'<table><tbody>{rows}</tbody></table></details>')
    return "\n".join(parts)


def svg_body(path):
    """SVG file without its XML prolog, to be put inside a page. Browsers show
    the <title> of an element on hover, not the xlink:title that dot writes:
    the descriptions become <title> elements, and the titles naming the graph
    objects (doxygen ids) are removed."""
    with open(path) as f:
        content = f.read()
    content = content[content.find("<svg"):]
    content = re.sub(r'(<g id="[^"]*" class="(?:graph|node|edge|cluster)">\n)<title>[^<]*</title>\n', r"\1", content)
    return re.sub(r'(<a xlink:href="[^"]*" xlink:title="([^"]*)">)', r"\1<title>\2</title>", content)


def write_reference(module, classes, namespaces, source, out):
    page = ("<!doctype html><meta charset='utf-8'>"
            f"<title>IChem {module} classes</title><style>{REFERENCE_STYLE}</style>"
            f"<h1>{module}</h1><p><a href='index.html'>All modules</a></p>"
            f"<section class='diagram'>{svg_body(os.path.join(out, f'classes_{module}.svg'))}</section>"
            f"<h2>Reference</h2><section class='reference'>\n{reference_html(module, classes, namespaces, source)}\n"
            f"</section><script>{OPEN_TARGET}</script>\n")
    write(out, f"classes_{module}.html", page)


def undocumented(classes, namespaces, source):
    """What the diagrams and references of the IChem 6 modules show without a description"""
    items = []
    def add(member_or_class, what):
        items.append((relative(member_or_class.path, source), member_or_class.line, what))
    for c in classes.values():
        if c.module in LEGACY:
            continue
        if not c.brief:
            add(c, f"class {c.name}")
        for m in c.variables + c.functions:
            if not m.brief:
                add(m, f"{'field' if m.kind == 'variable' else 'method'} {c.name}::{m.name}")
    modules = {c.module for c in classes.values()} | set(namespaces.enums) | set(namespaces.functions)
    for module in sorted(m for m in modules if m not in LEGACY):
        for e, name, _ in module_enums(module, classes, namespaces):
            if not e.brief:
                add(e, f"enum {name}")
            for _, value, _, brief in e.values:
                if not brief:
                    items.append((relative(e.path, source), e.line, f"enum value {name}::{value}"))
        for m in namespaces.functions.get(module, []):
            if not m.brief:
                add(m, f"function {m.namespace}::{m.name}")
        for m in namespaces.constants.get(module, []):
            if not m.brief:
                add(m, f"constant {m.namespace}::{m.name}")
    return sorted(set(items))


################################################################################
##################################### OUTPUT ###################################
################################################################################

def write(out, name, content):
    with open(os.path.join(out, name), "w") as f:
        f.write(content)


def render(out, name, dot_text, dot):
    write(out, name + ".dot", dot_text + "\n")
    subprocess.run([dot, "-Tsvg", os.path.join(out, name + ".dot"), "-o", os.path.join(out, name + ".svg")],
                   check=True)


def write_index(out, modules):
    target = lambda m: f"classes_{m}.svg" if m in LEGACY else f"classes_{m}.html"
    items = "".join(f'<li><a href="{target(m)}">{m}</a>{" (legacy)" if m in LEGACY else ""}</li>' for m in modules)
    write(out, "index.html",
          "<!doctype html><meta charset='utf-8'><title>IChem UML</title>"
          "<body style='font-family:sans-serif;margin:2em'><h1>IChem UML diagrams</h1>"
          "<h2>Modules</h2><p><a href='modules.svg'><img src='modules.svg' style='max-width:100%'></a></p>"
          f"<h2>Classes per module</h2><ul>{items}</ul></body>\n")


def check(source, depends_file):
    """Includes between modules against the declared dependencies; 0 when they agree"""
    declared = {}
    with open(depends_file) as f:
        for line in f:
            if ":" in line:
                name, depends = line.split(":", 1)
                declared[name.strip()] = set(depends.split())
    stats, edges = module_graph(source)

    errors = [f"{m}: module without declared dependencies" for m in sorted(stats) if m not in declared]
    for (a, b), n in sorted(edges.items()):
        if a in declared and b not in declared[a]:
            errors.append(f"{a} includes {n} header(s) of {b} but does not declare it")
    declared_edges = {(a, b): 1 for a, depends in declared.items() for b in depends}
    order = layer_order(set(declared) | {b for _, b in declared_edges}, declared_edges)
    rank = {m: i for i, m in enumerate(order)}
    errors += [f"declared dependency {a} -> {b} makes a cycle" for (a, b) in sorted(declared_edges)
               if rank[b] < rank[a]]

    for error in errors:
        print("ERROR: " + error)
    print(f"{len(stats)} modules, {sum(edges.values())} includes between modules: "
          + ("layers respected" if not errors else f"{len(errors)} error(s)"))
    return 1 if errors else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--source", required=True, help="the source/ directory of IChem")
    parser.add_argument("--xml", help="doxygen XML output directory")
    parser.add_argument("--out", help="output directory")
    parser.add_argument("--check", metavar="DEPENDS_FILE",
                        help="check the includes against the declared module dependencies")
    parser.add_argument("--dot", default="dot", help="Graphviz dot executable")
    parser.add_argument("--members", action="store_true",
                        help="also show fields and public methods in the legacy classes")
    parser.add_argument("--undocumented", action="store_true",
                        help="list the classes and members of the IChem 6 modules without a description")
    args = parser.parse_args()

    source = os.path.abspath(args.source)
    if args.check:
        return check(source, args.check)
    if args.undocumented:
        if not args.xml:
            parser.error("--xml is required to list the undocumented members")
        items = undocumented(read_classes(args.xml, source), read_namespaces(args.xml, source), source)
        for path, line, what in items:
            print(f"{path}:{line}: {what}")
        print(f"{len(items)} without description")
        return 1 if items else 0
    if not args.xml or not args.out:
        parser.error("--xml and --out are required to draw the diagrams")
    os.makedirs(args.out, exist_ok=True)
    stats, edges = module_graph(source)
    classes = read_classes(args.xml, source)
    namespaces = read_namespaces(args.xml, source)
    order, feedback = write_module_graph(stats, edges, classes, args.out, args.dot)
    modules = sorted({c.module for c in classes.values()})
    for m in modules:
        write_class_diagram(m, classes, namespaces, source, args.out, args.dot, args.members)
    write_index(args.out, modules)

    print(f"{len(stats)} modules, {len(classes)} classes, {sum(edges.values())} includes between modules; "
          f"diagrams in {args.out}")
    print("layer order (users first): " + " > ".join(order))
    for a, b, n in feedback:
        print(f"include against the layers: {a} -> {b} ({n})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
