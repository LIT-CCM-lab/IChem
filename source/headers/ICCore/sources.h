#ifndef ICCORE_SOURCES_H
#define ICCORE_SOURCES_H

#include <memory>
#include <vector>

#include "headers/ICCore/entity.h"

/**
 * @file sources.h
 * @brief Reader roles. A file format implements one or several of them:
 *  - RecordSource: topology + coordinates per record (MOL2, PDB, later mmCIF, SDF)
 *  - TopologySource: topology only (later TOP, PRMTOP, PSF)
 *  - ConformationSource: coordinates only, streamed (later NetCDF, DCD, XTC)
 */
namespace ICCore
{

/** @brief One record of a structure file: its topology and its coordinates */
struct Record
{
    std::shared_ptr<const Topology> topology;
    Conformation                    conformation;
};

class RecordSource
{
public:
    virtual ~RecordSource() = default;

    /** @return false when there is no record left */
    virtual bool next(Record& record) = 0;
};

class TopologySource
{
public:
    virtual ~TopologySource() = default;

    virtual std::shared_ptr<const Topology> readTopology() = 0;
};

class ConformationSource
{
public:
    virtual ~ConformationSource() = default;

    /**
     * @brief Read the next conformation of the given topology
     * @return false when there is no conformation left
     */
    virtual bool next(const Topology& topology, Conformation& conformation) = 0;
};

/**
 * @brief Add every record of a source to the registry
 * @return the conformation of each record, in record order
 */
std::vector<ConformationRef> loadRecords(RecordSource& source,
                                         EntityRegistry& registry,
                                         EntityRole role);

}

#endif // ICCORE_SOURCES_H
