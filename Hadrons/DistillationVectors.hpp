/*
 * DistillationVectors.hpp, part of Hadrons (https://github.com/aportelli/Hadrons)
 *
 * Copyright (C) 2015 - 2023
 *
 * Author: Antonin Portelli <antonin.portelli@me.com>
 * Author: Felix Erben <felix.erben@ed.ac.uk>
 * Author: Peter Boyle <paboyle@ph.ed.ac.uk>
 * Author: nelsonlachini <nelsonlachini@gmail.com>
 *
 * Hadrons is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 2 of the License, or
 * (at your option) any later version.
 *
 * Hadrons is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with Hadrons.  If not, see <http://www.gnu.org/licenses/>.
 *
 * See the full license in the file "LICENSE" in the top level distribution 
 * directory.
 */

/*  END LEGAL */
#ifndef Distillation_Vectors_hpp_
#define Distillation_Vectors_hpp_

#include <Hadrons/Global.hpp>
#include <Hadrons/Environment.hpp>
#include <cstdio>
#include <cstring>
#include <unistd.h>

BEGIN_HADRONS_NAMESPACE

/******************************************************************************
 *                  Methods for distillation vectors I/O                  *
 ******************************************************************************/
class DistillationVectorsIo
{
public:
    struct Record: Serializable
    {
        GRID_SERIALIZABLE_CLASS_MEMBERS(Record,
                                        int, nNoise,
                                        int, nDL,
                                        int, nDS, 
                                        int, nDT, 
                                        std::vector<int>, timeSources,
                                        std::string, vecType,
                                        unsigned int, index);
        Record(void): index(0) {}
    };
public:
    template <typename Field>
    static void write(const std::string fileStem, 
                         std::vector<Field> &vec, 
                         const std::string vecType, 
                         const int nNoise, 
                         const int nDL,
                         const int nDS, 
                         const int nDT, 
                         std::vector<int> timeSources,
                         const bool multiFile, 
                         const int trajectory = -1);
    template <typename Field>
    static void read(std::vector<Field> &vec, 
                         const std::string fileStem,
                         const int nNoise, 
                         const int nDL,
                         const int nDS, 
                         const int nDT, 
                         const bool multiFile, 
                         const int trajectory = -1);
    template <typename Field>
    static void componentWriter(ScidacWriter &binWriter,
                         Field &vec, 
                         const std::string vecType, 
                         const int nNoise, 
                         const int nDL,
                         const int nDS, 
                         const int nDT, 
                         std::vector<int> timeSources,
                         const int componentIndex, 
                         const int trajectory);
    template <typename Field>
    static void writeComponent(const std::string fileStem, 
                         Field &vec, 
                         const std::string vecType, 
                         const int nNoise, 
                         const int nDL,
                         const int nDS, 
                         const int nDT, 
                         std::vector<int> timeSources,
                         const int componentIndex, 
                         const int trajectory = -1);
    template <typename Field>
    static void componentReader(ScidacReader binReader,
                         Field &vec, 
                         const int nNoise, 
                         const int nDL,
                         const int nDS, 
                         const int nDT, 
                         const int componentIndex);
    template <typename Field>
    static void readComponent(Field &vec, 
                         const std::string fileStem,
                         const int nNoise, 
                         const int nDL,
                         const int nDS, 
                         const int nDT, 
                         const int componentIndex, 
                         const int trajectory = -1);
    template <typename Field>
    static void pkgComponentReader(ScidacReader binReader,
                         Field &vec, 
                         const int nNoise, 
                         const int nDL,
                         const int nDS, 
                         const int nDT, 
                         const int componentIndex, 
                         const int skip);
    template <typename Field>
    static void readPkgComponent(Field &vec, 
                         const std::string filename, 
                         const int nNoise, 
                         const int nDL,
                         const int nDS, 
                         const int nDT, 
                         const int componentIndex,
                         const int skip);
    // Position an open reader at the start of SciDAC field record k (counted from 0) of its file,
    // so that the next readScidacFieldRecord reads record k. Skipping records with
    // skipScidacFieldRecord costs six small reads per record (one per LIME header), which on Lustre
    // can cost as much as reading the record. Here the records are located with a few windowed
    // reads instead: the record stride is measured from records 0 and 1, and record k is searched
    // for in a window around format0 + k*stride (record sizes drift by a few bytes, because the
    // XML metadata lengths vary). Returns false, with the reader untouched, if record k is not
    // found; the caller should then skip records as before. Callers must still check the index
    // of the record they read.
    static inline bool seekFieldRecord(ScidacReader &reader, const uint64_t k)
    {
        const uint32_t      limeMagic  = 0x456789ab;
        const std::string   formatType = "grid-format";
        const int64_t       hdrBytes   = 144;
        const int64_t       window     = 64*1024;
        const int           fd         = fileno(reader.File);
        std::vector<char>   buf;

        auto readAt = [&](const int64_t offset, const int64_t n)
        {
            buf.assign(n, 0);
            int64_t got = 0;
            while (got < n)
            {
                const ssize_t r = pread(fd, buf.data() + got, n - got, offset + got);
                if (r <= 0) break;
                got += r;
            }
            buf.resize(got);
        };
        auto be32 = [&](const int64_t p)
        {
            const unsigned char *b = reinterpret_cast<const unsigned char *>(buf.data()) + p;
            return (uint32_t(b[0]) << 24) | (uint32_t(b[1]) << 16) | (uint32_t(b[2]) << 8) | uint32_t(b[3]);
        };
        auto be64 = [&](const int64_t p)
        {
            return (uint64_t(be32(p)) << 32) | uint64_t(be32(p + 4));
        };
        // LIME headers start at 8-byte aligned file offsets; returns the file offsets of the
        // headers of the given type in buf (read from file offset base)
        auto findHeaders = [&](const int64_t base, const std::string &type)
        {
            std::vector<int64_t> found;
            for (int64_t p = (8 - base % 8) % 8; p + hdrBytes <= static_cast<int64_t>(buf.size()); p += 8)
            {
                if ((be32(p) == limeMagic) && (std::strncmp(buf.data() + p + 16, type.c_str(), type.size() + 1) == 0))
                {
                    found.push_back(base + p);
                }
            }
            return found;
        };

        // record 0: its grid-format header, then the end of its binary payload
        readAt(0, window);
        std::vector<int64_t> f0 = findHeaders(0, formatType);
        std::vector<int64_t> b0 = findHeaders(0, "ildg-binary-data");
        if (f0.empty() || b0.empty())
        {
            return false;
        }
        const int64_t format0 = f0[0];
        const int64_t binPos0 = b0[0];
        // the LIME data length is bytes 8-15 of the header (buf holds the file from offset 0 here)
        const int64_t binEnd0 = binPos0 + hdrBytes + ((static_cast<int64_t>(be64(binPos0 + 8)) + 7)/8)*8;
        int64_t target = format0;
        if (k > 0)
        {
            // record 1 starts after record 0's binary payload and its two trailing records
            readAt(binEnd0, window);
            std::vector<int64_t> f1 = findHeaders(binEnd0, formatType);
            if (f1.empty())
            {
                return false;
            }
            const int64_t stride    = f1[0] - format0;
            const int64_t predicted = format0 + static_cast<int64_t>(k)*stride;
            // the drift from the prediction grows along the file (up to ~65 kB seen at the end of
            // a 5760-record file); widen the window once if needed. A +-1 MB window is much
            // smaller than a record (~6.3 MB), so it holds at most one record start.
            std::vector<int64_t> fk;
            for (const int64_t halfWidth : {window, int64_t(1024*1024)})
            {
                const int64_t lo = std::max<int64_t>(0, predicted - halfWidth);
                readAt(lo, 2*halfWidth);
                fk = findHeaders(lo, formatType);
                if (!fk.empty())
                {
                    break;
                }
            }
            if (fk.empty())
            {
                return false;
            }
            target = fk[0];
            for (auto p : fk)
            {
                if (std::abs(p - predicted) < std::abs(target - predicted))
                {
                    target = p;
                }
            }
        }
        if (fseeko(reader.File, static_cast<off_t>(target), SEEK_SET) != 0)
        {
            return false;
        }
        // a fresh LIME reader reads its first header at the current file position. The old reader
        // is deliberately not destroyed (a small struct per jump): Grid's own close() does not
        // destroy it either, and destroying it must not risk closing reader.File.
        reader.LimeR = limeCreateReader(reader.File);

        return true;
    }
private:
    static inline std::string vecFilename(const std::string stem, 
                                          const int traj, 
                                          const bool multiFile)
    {
        std::string t = (traj < 0) ? "" : ("." + std::to_string(traj));

        if (multiFile)
        {
            return stem + t;
        }
        else
        {
            return stem + t + ".bin";
        }
    }
};


/******************************************************************************
 *               distillation vectors I/O template implementation               *
 ******************************************************************************/
template <typename Field>
void DistillationVectorsIo::write(const std::string fileStem, 
                                    std::vector<Field> &vec, 
                                    const std::string vecType, 
                                    const int nNoise, 
                                    const int nDL,
                                    const int nDS, 
                                    const int nDT, 
                                    std::vector<int> timeSources,
                                    const bool multiFile, 
                                    const int trajectory)
{
    Record       record;
    GridBase     *grid = vec[0].Grid();
    ScidacWriter binWriter(grid->IsBoss());
    std::string  filename = vecFilename(fileStem, trajectory, multiFile);

    record.vecType = vecType;
    record.nNoise = nNoise;
    record.nDL = nDL;
    record.nDS = nDS;
    record.nDT = nDT;
    record.timeSources = timeSources;
    if (multiFile)
    {
        std::string fullFilename;

        for (unsigned int i = 0; i < vec.size(); ++i)
        {
            fullFilename = filename + "/elem" + std::to_string(i) + ".bin";

            LOG(Message) << "Writing vector " << i << std::endl;
            makeFileDir(fullFilename, grid);
            binWriter.open(fullFilename);
            record.index = i;
            binWriter.writeScidacFieldRecord(vec[i], record);
            binWriter.close();
        }
    }
    else
    {
        makeFileDir(filename, grid);
        binWriter.open(filename);
        for (unsigned int i = 0; i < vec.size(); ++i)
        {
            LOG(Message) << "Writing vector " << i << std::endl;
            record.index = i;
            binWriter.writeScidacFieldRecord(vec[i], record);
        }
        binWriter.close();
    }
}

template <typename Field>
void DistillationVectorsIo::read(std::vector<Field> &vec, 
                                    const std::string fileStem, 
                                    const int nNoise, 
                                    const int nDL,
                                    const int nDS, 
                                    const int nDT, 
                                    const bool multiFile, 
                                    const int trajectory)
{
    Record       record;
    ScidacReader binReader;
    std::string  filename = vecFilename(fileStem, trajectory, multiFile);

    if (multiFile)
    {
        std::string fullFilename;

        for (unsigned int i = 0; i < vec.size(); ++i)
        {
            fullFilename = filename + "/elem" + std::to_string(i) + ".bin";

            LOG(Message) << "Reading vector " << i << std::endl;
            binReader.open(fullFilename);
            binReader.readScidacFieldRecord(vec[i], record);
            binReader.close();
            if (record.index != i)
            {
                HADRONS_ERROR(Io, "vector index mismatch");
            }
            if (record.nNoise != nNoise || record.nDL != nDL || record.nDS != nDS || record.nDT != nDT )
            {
                HADRONS_ERROR(Io, "dilution parameter mismatch");
            }
        }
    }
    else
    {
        binReader.open(filename);
        for (unsigned int i = 0; i < vec.size(); ++i)
        {
            LOG(Message) << "Reading vector " << i << std::endl;
            binReader.readScidacFieldRecord(vec[i], record);
            if (record.index != i)
            {
                HADRONS_ERROR(Io, "vector index mismatch");
            }
        }
        binReader.close();
    }
}


/******************************************************************************
 *               distillation vectors I/O template implementation             *
 *               version for single component                                 *
 ******************************************************************************/
template <typename Field>
void DistillationVectorsIo::componentWriter(ScidacWriter &binWriter,
                                    Field &vec, 
                                    const std::string vecType, 
                                    const int nNoise, 
                                    const int nDL,
                                    const int nDS, 
                                    const int nDT, 
                                    std::vector<int> timeSources,
                                    const int componentIndex, 
                                    const int trajectory)
{
    Record record;
    record.vecType = vecType;
    record.nNoise = nNoise;
    record.nDL = nDL;
    record.nDS = nDS;
    record.nDT = nDT;
    record.timeSources = timeSources;

    LOG(Message) << "Writing vector " << componentIndex << std::endl;
    record.index = componentIndex;
    binWriter.writeScidacFieldRecord(vec, record);
}

/* legacy function to write out to single file per component; now just intialises writer once per componenet and passes componentWriter */
template <typename Field>
void DistillationVectorsIo::writeComponent(const std::string fileStem, 
                                    Field &vec, 
                                    const std::string vecType, 
                                    const int nNoise, 
                                    const int nDL,
                                    const int nDS, 
                                    const int nDT, 
                                    std::vector<int> timeSources,
                                    const int componentIndex, 
                                    const int trajectory)
{
    GridBase     *grid = vec.Grid();
    ScidacWriter binWriter(grid->IsBoss());

    std::string filename = vecFilename(fileStem, trajectory, 1);
    std::string fullFilename = filename + "/elem" + std::to_string(componentIndex) + ".bin";

    makeFileDir(fullFilename, grid);
    binWriter.open(fullFilename);
    componentWriter<Field>(binWriter, vec, vecType, nNoise, nDL, nDS, nDT, timeSources, componentIndex, trajectory);
    binWriter.close();
}

template <typename Field>
void DistillationVectorsIo::componentReader(ScidacReader binReader,
                                    Field &vec, 
                                    const int nNoise, 
                                    const int nDL,
                                    const int nDS, 
                                    const int nDT, 
                                    const int componentIndex)
{
    Record       record;

    LOG(Message) << "Reading vector " << componentIndex << std::endl;
    binReader.readScidacFieldRecord(vec, record);
    if (record.index != componentIndex)
    {
        HADRONS_ERROR(Io, "vector index mismatch: record.index = " + std::to_string(record.index) + " and componentIndex = " + std::to_string(componentIndex));
    }
    if (record.nNoise != nNoise || record.nDL != nDL || record.nDS != nDS || record.nDT != nDT )
    {
        HADRONS_ERROR(Io, "dilution parameter mismatch");
    }
}

template <typename Field>
void DistillationVectorsIo::pkgComponentReader(ScidacReader binReader,
                                    Field &vec, 
                                    const int nNoise, 
                                    const int nDL,
                                    const int nDS, 
                                    const int nDT, 
                                    const int componentIndex, 
                                    const int skip)
{
    for (unsigned int i = 0; i < skip; i++) 
    {
        binReader.skipScidacFieldRecord();
    }

    Record       record;

    LOG(Message) << "Reading vector " << componentIndex << std::endl;
    binReader.readScidacFieldRecord(vec, record);
    if (record.index != componentIndex)
    {
        HADRONS_ERROR(Io, "vector index mismatch: record.index = " + std::to_string(record.index) + " and componentIndex = " + std::to_string(componentIndex));
    }
    if (record.nNoise != nNoise || record.nDL != nDL || record.nDS != nDS || record.nDT != nDT )
    {
        HADRONS_ERROR(Io, "dilution parameter mismatch");
    }
}

template <typename Field>
void DistillationVectorsIo::readComponent(Field &vec, 
                                    const std::string fileStem, 
                                    const int nNoise, 
                                    const int nDL,
                                    const int nDS, 
                                    const int nDT, 
                                    const int componentIndex, 
                                    const int trajectory)
{
    ScidacReader binReader;

    std::string filename = vecFilename(fileStem, trajectory, 1);
    std::string fullFilename = filename + "/elem" + std::to_string(componentIndex) + ".bin";

    binReader.open(fullFilename);
    componentReader<Field>(binReader, vec, nNoise, nDL, nDS, nDT, componentIndex);
    binReader.close();
}

template <typename Field>
void DistillationVectorsIo::readPkgComponent(Field &vec, 
                                    const std::string filename, 
                                    const int nNoise, 
                                    const int nDL,
                                    const int nDS, 
                                    const int nDT, 
                                    const int componentIndex, 
                                    const int skip)
{
    ScidacReader binReader;
    binReader.open(filename);
    for (unsigned int i = 0; i < skip; i++) 
    {
        binReader.skipScidacFieldRecord();
    }
    componentReader<Field>(binReader, vec, nNoise, nDL, nDS, nDT, componentIndex);
    binReader.close();
}

END_HADRONS_NAMESPACE

#endif // Distillation_Vectors_hpp_
