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
  used by the module are grey.
- .mmd files: the same diagrams as Mermaid text; modules.md: one table row
  per module (files, lines, classes, dependencies).

Usage: uml.py --source <IChem>/source --xml <doxygen xml dir> --out <dir>
              [--dot <dot executable>] [--members]
       uml.py --source <IChem>/source --check <build>/module_depends.txt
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

class Klass:
    def __init__(self, refid, name, kind, module):
        self.refid, self.name, self.kind, self.module = refid, name, kind, module
        self.bases = []      # refids
        self.members = []    # (target refid, "composition" | "association", many)
        self.fields = []     # "name : type"
        self.methods = []    # "name(args)"


VIEW = re.compile(r"\*|&|shared_ptr|weak_ptr|\bspan\b|string_view|reference_wrapper")
MANY = re.compile(r"vector|array|\bspan\b|list|deque|map|set|IndexTable")


def text(element):
    return "".join(element.itertext()).strip() if element is not None else ""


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
        path = location.get("file", "")
        if not os.path.isabs(path):
            path = os.path.join(os.path.dirname(source), path)
        module = module_of(path, source)
        if module is None:
            continue
        klass = Klass(refid, text(definition.find("compoundname")), compound.get("kind"), module)
        klass.bases = [b.get("refid") for b in definition.findall("basecompoundref") if b.get("refid")]
        for member in definition.iter("memberdef"):
            if member.get("kind") == "variable" and member.get("static") != "yes":
                type_element = member.find("type")
                type_text = text(type_element)
                klass.fields.append(f"{text(member.find('name'))} : {type_text}")
                relation = "association" if VIEW.search(type_text) else "composition"
                many = bool(MANY.search(type_text))
                for ref in type_element.iter("ref") if type_element is not None else []:
                    if ref.get("kindref") == "compound":
                        klass.members.append((ref.get("refid"), relation, many))
            elif member.get("kind") == "function" and member.get("prot") == "public":
                klass.methods.append(text(member.find("name")) + "()")
        classes[refid] = klass
    return classes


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


def write_class_diagram(module, classes, out, dot, members):
    own = [c for c in classes.values() if c.module == module]
    if not own:
        return 0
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

    shape = "plaintext" if members else "box"
    lines = [f'digraph "{module}" {{', "  rankdir=BT; nodesep=0.3; ranksep=0.5;",
             f'  node [shape={shape}, fontname="Helvetica", fontsize=10, style=filled, fillcolor="{colour(module)}"];',
             '  edge [fontname="Helvetica", fontsize=8];']
    related = {a for a, _, _, _ in edges} | {b for _, b, _, _ in edges}
    for c in sorted(own, key=lambda c: c.name):
        if c.refid in related:
            lines.append(f"  {node_id(c.refid)} [label={uml_label(c, members)}];")
    # Classes without relation: a grid, apart
    alone = [c for c in sorted(own, key=lambda c: c.name) if c.refid not in related]
    if alone:
        lines.append('  subgraph cluster_alone { label="No relation in the module"; style=dashed; color="#999999"; '
                     'fontname="Helvetica"; fontsize=9;')
        rows = [alone[i:i + 5] for i in range(0, len(alone), 5)]
        for row in rows:
            for c in row:
                lines.append(f"    {node_id(c.refid)} [label={uml_label(c, members)}];")
            lines.append("    { rank=same; " + " ".join(node_id(c.refid) for c in row) + " }")
        for upper, lower in zip(rows[1:], rows):
            lines.append(f"    {node_id(lower[0].refid)} -> {node_id(upper[0].refid)} [style=invis];")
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
    return len(own)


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
    items = "".join(f'<li><a href="classes_{m}.svg">{m}</a></li>' for m in modules)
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
    parser.add_argument("--members", action="store_true", help="show fields and public methods in the classes")
    args = parser.parse_args()

    source = os.path.abspath(args.source)
    if args.check:
        return check(source, args.check)
    if not args.xml or not args.out:
        parser.error("--xml and --out are required to draw the diagrams")
    os.makedirs(args.out, exist_ok=True)
    stats, edges = module_graph(source)
    classes = read_classes(args.xml, source)
    order, feedback = write_module_graph(stats, edges, classes, args.out, args.dot)
    modules = sorted({c.module for c in classes.values()})
    for m in modules:
        write_class_diagram(m, classes, args.out, args.dot, args.members)
    write_index(args.out, modules)

    print(f"{len(stats)} modules, {len(classes)} classes, {sum(edges.values())} includes between modules; "
          f"diagrams in {args.out}")
    print("layer order (users first): " + " > ".join(order))
    for a, b, n in feedback:
        print(f"include against the layers: {a} -> {b} ({n})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
