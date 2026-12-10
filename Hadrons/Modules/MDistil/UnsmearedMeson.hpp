#ifndef Hadrons_MDistil_UnsmearedMeson_hpp_
#define Hadrons_MDistil_UnsmearedMeson_hpp_

#include <Hadrons/Global.hpp>
#include <Hadrons/Module.hpp>
#include <Hadrons/ModuleFactory.hpp>
#include <Hadrons/TimerArray.hpp>
#include <Hadrons/Serialization.hpp>
#include <Hadrons/Modules/MDistil/Base.hpp>

BEGIN_HADRONS_NAMESPACE

/************************************************************
 *                   UnsmearedMeson                         *
 * Computes the following diagram:                          *
 *                                                          *
 *                                                          *
 *           _______________                                *
 *          /               \                               *
 *         /                 \                              *
 *        /                   \                             *
 *  M(rho1,rho2)            M(phi1,phi2)                    *
 *        \                   /                             *
 *         \                 /                              *
 *          \_______________/                               *
 *                                                          *
 *                                                          *
 *      tSrc                   tSnk                         *
 *                                                          *
 *  corr(tSnk) = sum_{d1,d2} C(d1,d2) M(rho1,rho2; p)(d2,d1)*
 *  C(d1,d2)   = sum_x phi1[d1](x)^dag e^{-ipx} Gamma       *
 *                     phi2[d2](x)                          *
 *  i.e. the sink is projected to momentum -p, with the     *
 *  same e^{ipx} convention as the meson fields.            *
 *                                                          *
 ************************************************************/
BEGIN_MODULE_NAMESPACE(MDistil)

class UnsmearedMesonPar: Serializable
{
public:
    GRID_SERIALIZABLE_CLASS_MEMBERS(UnsmearedMesonPar,
                                    std::string,               output,          // file stem for the out file
                                    std::string,               RhoRhoStem,      // file stem for the rho-rho MFs
                                    std::string,               RhoRhoField,     // M(rho,rho) meson field for the Kpi
                                    std::string,               vectorStemC,     // charm
                                    std::string,               vectorStemL,     // light
                                    int,                       readRaw3DField,  // read raw perambulator output (1) or converted files (0)
                                    std::string,               rawTimeSources,  // time sources of the raw data
                                    std::string,               noisePol,        // noise policy of v1 - assert compatibility with M(rho,rho)
                                    std::vector<unsigned int>, tSrcs,           // source times
                                    std::string,               gammas,          // list of gamma matrices to go at sink
                                    std::vector<std::string>,  moms,            // list of momenta
                                   );
};

template <typename FImpl>
class TUnsmearedMeson: public Module<UnsmearedMesonPar>
{
public:
    FERM_TYPE_ALIASES(FImpl,);
    class Result: Serializable
    {
    public:
        GRID_SERIALIZABLE_CLASS_MEMBERS(Result,
                                        std::string,          gammaSrc,
                                        std::string,          gammaSnk,
                                        std::string,          momSrc,
                                        std::string,          momSnk,
                                        unsigned int,         tSrc,
                                        std::vector<Complex>, corr);
    };
    // constructor
    TUnsmearedMeson(const std::string name);
    // destructor
    virtual ~TUnsmearedMeson(void) {};
    // dependency relation
    virtual std::vector<std::string> getInput(void);
    virtual std::vector<std::string> getOutput(void);
    // setup
    virtual void setup(void);
    // execution
    virtual void execute(void);
};

MODULE_REGISTER_TMP(UnsmearedMeson, TUnsmearedMeson<FIMPL>, MDistil);

/******************************************************************************
 *                 TUnsmearedMeson implementation                             *
 ******************************************************************************/
// constructor /////////////////////////////////////////////////////////////////
template <typename FImpl>
TUnsmearedMeson<FImpl>::TUnsmearedMeson(const std::string name)
: Module<UnsmearedMesonPar>(name)
{}

// dependencies/products ///////////////////////////////////////////////////////
template <typename FImpl>
std::vector<std::string> TUnsmearedMeson<FImpl>::getInput(void)
{
    std::vector<std::string> in = {par().noisePol};

    return in;
}

template <typename FImpl>
std::vector<std::string> TUnsmearedMeson<FImpl>::getOutput(void)
{
    std::vector<std::string> out = {getName()+"_ll",getName()+"_cl",getName()+"_cc"};

    return out;
}

// setup ///////////////////////////////////////////////////////////////////////
template <typename FImpl>
void TUnsmearedMeson<FImpl>::setup(void)
{
    GridCartesian * gridHD = envGetGrid(FermionField);
    GridCartesian * gridLD = envGetSliceGrid(FermionField,gridHD->Nd() -1);

    envTmp   (FermionField,      "chi"           ,1, gridLD);
    envTmp   (ComplexField,      "coor3d"        ,1, gridLD);

    auto &dilNoise = envGet(DistillationNoise<FImpl>, par().noisePol);
    int nDL = dilNoise.dilutionSize(DistillationNoise<FImpl>::Index::l);
    int nDS = dilNoise.dilutionSize(DistillationNoise<FImpl>::Index::s);
    int nDil = nDL * nDS;

    if (!par().vectorStemC.empty())
    {
        envTmp(std::vector<FermionField>, "charmSlices",      1, nDil, gridLD);
        envTmp(std::vector<FermionField>, "gammaCharmSlices", 1, nDil, gridLD);
    }
    if (!par().vectorStemL.empty())
    {
        envTmp(std::vector<FermionField>, "lightSlices",      1, nDil, gridLD);
        envTmp(std::vector<FermionField>, "gammaLightSlices", 1, nDil, gridLD);
    }

    if (par().readRaw3DField == 0)
    {
        GridCartesian * gridDD = getDilutionGrid(gridHD, gridLD, nDil);

        envTmp(FermionField,    "fermionDDtmp" ,1, gridDD);
    }

    envCreate(HadronsSerializable, getName()+"_ll", 1, 0);
    envCreate(HadronsSerializable, getName()+"_cl", 1, 0);
    envCreate(HadronsSerializable, getName()+"_cc", 1, 0);
}

// execution ///////////////////////////////////////////////////////////////////
template <typename FImpl>
void TUnsmearedMeson<FImpl>::execute(void)
{
    const bool hasC = !par().vectorStemC.empty();
    const bool hasL = !par().vectorStemL.empty();

    if (!hasC && !hasL) {
        HADRONS_ERROR(Argument, "at least one of vectorStemC and vectorStemL must be filled");
    } else if (!hasC) {
        LOG(Message) << "vectorStemC is empty, only computing pion (ll) correlator(s)" << std::endl;
    } else if (!hasL) {
        LOG(Message) << "vectorStemL is empty, only computing etac (cc) correlator(s)" << std::endl;
    } else {
        LOG(Message) << "both vectorStems are given, computing pion (ll), etac (cc), and D meson (cl) correlator(s)" << std::endl;
    }

    // general grid setup
    GridCartesian * gridHD = envGetGrid(FermionField);
    GridCartesian * gridLD = envGetSliceGrid(FermionField,gridHD->Nd() -1);
    const int Ntlocal{gridHD->LocalDimensions()[Tdir]};
    const int Ntfirst{gridHD->LocalStarts()[Tdir]};
    int nT=env().getDim(Tdir);
    const std::string traj = std::to_string(vm().getTrajectory());

    // source momenta and the corresponding sink momenta (-p), without duplicates
    std::vector<std::string>      momSrcs, momSnks;
    std::vector<std::vector<int>> pSnks;
    auto addMom = [&](const int i, const int j, const int k)
    {
        std::string mom1 = std::to_string(i) + "_" + std::to_string(j) + "_" + std::to_string(k);
        if (std::find(momSrcs.begin(), momSrcs.end(), mom1) == momSrcs.end())
        {
            momSrcs.push_back(mom1);
            momSnks.push_back(std::to_string(-i) + " " + std::to_string(-j) + " " + std::to_string(-k));
            pSnks.push_back({-i, -j, -k});
        }
    };
    if (par().moms.empty())
    {
        LOG(Message) << "You have not specified any momenta, so all possible combinations up to P^2 = 4 will be listed." << std::endl;
        for (int i = -2; i <= 2; i++)
        for (int j = -2; j <= 2; j++)
        for (int k = -2; k <= 2; k++)
        {
            if (i*i + j*j + k*k <= 4)
            {
                addMom(i, j, k);
            }
        }
    }
    else
    {
        LOG(Message) << "Using " << par().moms.size() << " possible momenta provided." << std::endl;
        for (auto mom : par().moms)
        {
            std::vector<int> momI = strToVec<int>(mom);
            if (momI.size() != 3)
            {
                HADRONS_ERROR(Size, "each momentum must have 3 components");
            }
            addMom(momI[0], momI[1], momI[2]);
        }
    }
    const int nMoms = momSrcs.size();

    LOG(Message) << "WARNING: Assuming ordering s + ns*(l + nl*t) in DilutedNoise.hpp. This code will break when this changes!" << std::endl;

    std::vector<unsigned int> tSrcs = par().tSrcs;
    for(auto tSrc : tSrcs)
    {
        if(tSrc>=nT)
        {
            HADRONS_ERROR(Range, "all tSrcs must be smaller than nT");
        }
    }

    // read input rho-rho fields, only the diagonal time slices tSrc
    std::string RhoRhoGamma = par().RhoRhoField;
    std::vector<std::vector<int>> tVec;
    for(auto tSrc : tSrcs)
    {
        std::vector<int> srcDiag = {static_cast<int>(tSrc), static_cast<int>(tSrc)};
        if(std::find(tVec.begin(), tVec.end(), srcDiag) == tVec.end())
        {
            tVec.push_back(srcDiag);
        }
    }
    // srcMat[ddx][tSrci] = M(rho,rho; p_ddx)(tSrc,tSrc)
    std::vector<std::vector<DistilMesonFieldMatrix<ComplexD>>> srcMat(nMoms);
    startTimer("MesonField IO");
    for (int ddx = 0; ddx < nMoms; ddx++)
    {
        std::string mfPath = par().RhoRhoStem + "rho-rho." + traj + "/" + RhoRhoGamma + "_p" + momSrcs[ddx] + ".h5";
        LOG(Message) << "reading " << mfPath << std::endl;
        TimerArray timer1;
        ContractionDistilMesonField<ComplexD,ComplexF> mf(mfPath, nT, timer1, tVec);
        for(auto tSrc : tSrcs)
        {
            srcMat[ddx].push_back(mf(tSrc,tSrc,tSrc));
        }
    }
    stopTimer("MesonField IO");

    // noise class -- assert they are identical and an "exact distillation" policy
    auto &dilNoise = envGet(DistillationNoise<FImpl>, par().noisePol);
    int nNoise = dilNoise.size();
    if(nNoise>1)
    {
        HADRONS_ERROR(Implementation, "UnsmearedMeson only implemented for exact distillation");
    }
    int nDL = dilNoise.dilutionSize(DistillationNoise<FImpl>::Index::l);
    int nDS = dilNoise.dilutionSize(DistillationNoise<FImpl>::Index::s);
    int nDT = dilNoise.dilutionSize(DistillationNoise<FImpl>::Index::t);
    const int nDil = nDL * nDS;
    for (auto &mats : srcMat)
    for (auto &m : mats)
    {
        if (m.rows() != nDil || m.cols() != nDil)
        {
            HADRONS_ERROR(Size, "rho-rho meson field dimensions do not match the dilution size");
        }
    }

    std::vector<Gamma::Algebra> gammas = strToVec<Gamma::Algebra>(par().gammas);

    std::vector<Result> clResults, ccResults, llResults;
    int resultSize = gammas.size()*tSrcs.size()*nMoms;
    clResults.resize(resultSize);
    ccResults.resize(resultSize);
    llResults.resize(resultSize);
    LOG(Message) << "Results objects have gammas (" << gammas.size() << ") * tSrcs (" << tSrcs.size()
                 << ") * nMoms (" << nMoms << ") = " << resultSize << " size" << std::endl;
    for (unsigned int tSrci = 0; tSrci < tSrcs.size(); tSrci++)
    {
        unsigned int tdx = tSrci*nMoms*gammas.size();
        for (int ddx = 0; ddx < nMoms; ddx++)
        for (unsigned int sdx = 0; sdx < gammas.size(); sdx++)
        {
            std::stringstream gamStr;
            gamStr << gammas[sdx];
            for (auto *results : {&clResults, &ccResults, &llResults})
            {
                Result &r = (*results)[tdx];
                r.gammaSnk = gamStr.str();
                r.gammaSrc = RhoRhoGamma;
                r.momSnk   = momSnks[ddx];
                r.momSrc   = momSrcs[ddx];
                r.tSrc     = tSrcs[tSrci];
                r.corr.assign(nT, Complex(0.0, 0.0));
            }
            tdx++;
        }
    }

    // sink phases e^{i p_snk x} on the 3D slice, p_snk = -p_src
    envGetTmp(ComplexField, coor3d);
    std::vector<ComplexField> snkPhase(nMoms, ComplexField(gridLD));
    std::vector<char>         snkZeroMom(nMoms);
    {
        const Complex i(0.0,1.0);
        for (int ddx = 0; ddx < nMoms; ddx++)
        {
            snkZeroMom[ddx] = (pSnks[ddx][0] == 0) && (pSnks[ddx][1] == 0) && (pSnks[ddx][2] == 0);
            snkPhase[ddx] = Zero();
            for (unsigned int mu = 0; mu < 3; mu++)
            {
                LatticeCoordinate(coor3d, mu);
                snkPhase[ddx] = snkPhase[ddx] + (static_cast<Real>(pSnks[ddx][mu])/env().getDim(mu))*coor3d;
            }
            snkPhase[ddx] = exp((Real)(2*M_PI)*i*snkPhase[ddx]);
        }
    }

    // Temporary objects
    envGetTmp(FermionField, chi);

    const bool readRaw3DField = (par().readRaw3DField != 0);
    std::vector<int> rawTimeSources;
    if(readRaw3DField)
    {
        if(!par().rawTimeSources.empty())
        {
            rawTimeSources = strToVec<int>(par().rawTimeSources);
        }
        else
        {
            rawTimeSources.resize(nDT);
            std::iota(rawTimeSources.begin(), rawTimeSources.end(), 0);
        }
    }
    auto getRawSourceOffset = [&](const unsigned int tSm)
    {
        auto sourceIt = std::find(rawTimeSources.begin(), rawTimeSources.end(), static_cast<int>(tSm));
        if(sourceIt == rawTimeSources.end())
        {
            HADRONS_ERROR(Io, "raw 3D field stem does not contain requested source time " + std::to_string(tSm));
        }
        return static_cast<int>(sourceIt - rawTimeSources.begin());
    };
    // with raw files, read the sources in file order so that each file is read in one forward pass
    std::vector<unsigned int> tSrcOrder(tSrcs.size());
    std::iota(tSrcOrder.begin(), tSrcOrder.end(), 0);
    if (readRaw3DField)
    {
        std::stable_sort(tSrcOrder.begin(), tSrcOrder.end(), [&](const unsigned int a, const unsigned int b)
        {
            return getRawSourceOffset(tSrcs[a]) < getRawSourceOffset(tSrcs[b]);
        });
    }

    auto readConvertedDD = [&](std::vector<FermionField> &slices, const std::string &stem, const unsigned int tSm,
                               const int tLoc)
    {
        envGetTmp(FermionField, fermionDDtmp);
        std::string tFileName = stem;
        tFileName.append("_DD");
        tFileName.append("_tSm");
        tFileName.append(std::to_string(tSm));
        tFileName.append("_tLoc");
        tFileName.append(std::to_string(tLoc));
        DistillationVectorsIo::readComponent(fermionDDtmp, tFileName, 1, nDL, nDS, nDT, 0, vm().getTrajectory());
        startTimer("ExtractSliceLocal");
        for (int id = 0; id < nDil; ++id) {
            ExtractSliceLocal(slices[id], fermionDDtmp, 0, id, Tdir);
        }
        stopTimer("ExtractSliceLocal");
    };
    auto readRawDDSlices = [&](std::vector<FermionField> &slices, ScidacReader &reader,
                               const std::string &filename, int &currentSourceOffset,
                               const unsigned int tSm)
    {
        const int sourceOffset = getRawSourceOffset(tSm);
        if ((currentSourceOffset < 0) || (sourceOffset < currentSourceOffset))
        {
            if (currentSourceOffset >= 0)
            {
                reader.close();
            }
            reader.open(filename);
            currentSourceOffset = 0;
        }

        // jump to the first record of this source instead of skipping record by record (six small
        // reads per record); fall back to skipping if the record cannot be located
        if (sourceOffset > currentSourceOffset)
        {
            const uint64_t target = static_cast<uint64_t>(sourceOffset) * nDil;
            if (DistillationVectorsIo::seekFieldRecord(reader, target))
            {
                LOG(Message) << "Positioned at field record " << target << " of " << filename << std::endl;
            }
            else
            {
                LOG(Warning) << "Could not locate field record " << target << " of " << filename
                             << "; skipping records instead" << std::endl;
                for (int i = 0; i < (sourceOffset - currentSourceOffset) * nDil; ++i)
                {
                    reader.skipScidacFieldRecord();
                }
            }
        }

        for (int id = 0; id < nDil; ++id)
        {
            std::array<unsigned int, 3> index = dilNoise.dilutionCoordinates(id);
            const int dk = index[DistillationNoise<FImpl>::Index::l];
            const int ds = index[DistillationNoise<FImpl>::Index::s];
            const int dSolve = dilNoise.dilutionIndex(tSm, dk, ds);
            DistillationVectorsIo::Record record;

            reader.readScidacFieldRecord(slices[id], record);
            if (record.index != static_cast<unsigned int>(dSolve))
            {
                HADRONS_ERROR(Io, "vector index mismatch: record.index = " + std::to_string(record.index) +
                                       " and componentIndex = " + std::to_string(dSolve));
            }
            if (record.nNoise != 1 || record.nDL != nDL || record.nDS != nDS || record.nDT != nDT)
            {
                HADRONS_ERROR(Io, "dilution parameter mismatch");
            }
        }
        currentSourceOffset = sourceOffset + 1;
    };

    // batched inner products, in column-major (BLAS) notation:
    //   A_{x,d1} = phi1[d1](x), B_{x,d2} = e^{i p_snk x} Gamma phi2[d2](x), C_{d1,d2} = (A^dag B)_{d1,d2}
    // x runs over all local site, spin and colour components; the field memory is copied
    // as is, which is fine since all fields share the same layout
    typedef typename FermionField::scalar_type   BlasScalar;
    typedef typename FermionField::scalar_object BlasSite;
    const int64_t blasK = gridLD->lSites()*static_cast<int64_t>(sizeof(BlasSite)/sizeof(BlasScalar));
    const size_t  blockSize = static_cast<size_t>(nDil)*nDil;
    deviceVector<BlasScalar> blasAL(hasL ? blasK*nDil : 0), blasAC(hasC ? blasK*nDil : 0);
    deviceVector<BlasScalar> blasB(blasK*nDil), blasC(3*blockSize);
    BlasScalar *blasALh = hasL ? &blasAL[0] : nullptr;
    BlasScalar *blasACh = hasC ? &blasAC[0] : nullptr;
    BlasScalar *blasBh  = &blasB[0];
    BlasScalar *blasCllh = &blasC[0], *blasCclh = &blasC[blockSize], *blasCcch = &blasC[2*blockSize];
    // light phi2: ll (and cl) in one batch; charm phi2: cc
    const int nLightBatch = hasL ? (hasC ? 2 : 1) : 0;
    deviceVector<BlasScalar *> lightAd(std::max(nLightBatch, 1)), lightBd(std::max(nLightBatch, 1)), lightCd(std::max(nLightBatch, 1));
    deviceVector<BlasScalar *> charmAd(1), charmBd(1), charmCd(1);
    if (hasL)
    {
        acceleratorPut(lightAd[0], blasALh);
        acceleratorPut(lightBd[0], blasBh);
        acceleratorPut(lightCd[0], blasCllh);
        if (hasC)
        {
            acceleratorPut(lightAd[1], blasACh);
            acceleratorPut(lightBd[1], blasBh);
            acceleratorPut(lightCd[1], blasCclh);
        }
    }
    if (hasC)
    {
        acceleratorPut(charmAd[0], blasACh);
        acceleratorPut(charmBd[0], blasBh);
        acceleratorPut(charmCd[0], blasCcch);
    }
    std::vector<BlasScalar> hostC(3*blockSize);
    GridBLAS BLAS;
    auto packField = [&](const FermionField &field, BlasScalar *dst)
    {
        autoView(field_v, field, AcceleratorRead);
        acceleratorCopyDeviceToDevice((void *)&field_v[0], (void *)dst, sizeof(BlasSite)*gridLD->lSites());
    };
    auto runGemm = [&](deviceVector<BlasScalar *> &Ad, deviceVector<BlasScalar *> &Bd, deviceVector<BlasScalar *> &Cd)
    {
        BLAS.gemmBatched(GridBLAS_OP_C, GridBLAS_OP_N,
                         nDil, nDil, static_cast<int>(blasK),
                         BlasScalar(1.0),
                         Ad,
                         Bd,
                         BlasScalar(0.0),
                         Cd);
        BLAS.synchronise();
    };
    // rank-local sum_{d1,d2} C(d1,d2) M(d2,d1), C column-major on the host
    auto traceCM = [&](const BlasScalar *C, const DistilMesonFieldMatrix<ComplexD> &M)
    {
        ComplexD res(0.0, 0.0);
        for (int id2 = 0; id2 < nDil; id2++)
        for (int id1 = 0; id1 < nDil; id1++)
        {
            const BlasScalar &c = C[id1 + id2*nDil];
            res += ComplexD(c.real(), c.imag())*M(id2,id1);
        }
        return res;
    };

    std::vector<FermionField> *pCharm = nullptr, *pLight = nullptr;
    std::vector<FermionField> *pGammaCharm = nullptr, *pGammaLight = nullptr;
    if (hasC)
    {
        envGetTmp(std::vector<FermionField>, charmSlices);
        envGetTmp(std::vector<FermionField>, gammaCharmSlices);
        pCharm      = &charmSlices;
        pGammaCharm = &gammaCharmSlices;
    }
    if (hasL)
    {
        envGetTmp(std::vector<FermionField>, lightSlices);
        envGetTmp(std::vector<FermionField>, gammaLightSlices);
        pLight      = &lightSlices;
        pGammaLight = &gammaLightSlices;
    }

    for (int t = 0; t < Ntlocal; t++)
    {
        const int tSnk = t + Ntfirst;

        ScidacReader charmReader, lightReader;
        int charmSourceOffset = -1;
        int lightSourceOffset = -1;
        const std::string charmFilename = par().vectorStemC + "." + traj + "/t" + std::to_string(tSnk) + "_pkg.bin";
        const std::string lightFilename = par().vectorStemL + "." + traj + "/t" + std::to_string(tSnk) + "_pkg.bin";

        for (auto tSrci : tSrcOrder)
        {
            const unsigned int tSrc = tSrcs[tSrci];

            // read perambulators
            if (hasC) {
                LOG(Message) << "Starting charm perambulator I/O for (tSrc,tSnk) = (" << tSrc << "," << tSnk << ")" << std::endl;
                startTimer("phi_c I/O");
                if (readRaw3DField) {
                    readRawDDSlices(*pCharm, charmReader, charmFilename, charmSourceOffset, tSrc);
                } else {
                    readConvertedDD(*pCharm, par().vectorStemC, tSrc, tSnk);
                }
                stopTimer("phi_c I/O");
            }
            if (hasL) {
                LOG(Message) << "Starting light perambulator I/O for (tSrc,tSnk) = (" << tSrc << "," << tSnk << ")" << std::endl;
                startTimer("phi_l I/O");
                if (readRaw3DField) {
                    readRawDDSlices(*pLight, lightReader, lightFilename, lightSourceOffset, tSrc);
                } else {
                    readConvertedDD(*pLight, par().vectorStemL, tSrc, tSnk);
                }
                stopTimer("phi_l I/O");
            }

            startTimer("computation");
            for (int id = 0; id < nDil; ++id)
            {
                if (hasL) packField((*pLight)[id], blasALh + id*blasK);
                if (hasC) packField((*pCharm)[id], blasACh + id*blasK);
            }
            for (unsigned int sdx = 0; sdx < gammas.size(); sdx++)
            {
                Gamma gam(gammas[sdx]);
                for (int id = 0; id < nDil; ++id)
                {
                    if (hasL) (*pGammaLight)[id] = gam*(*pLight)[id];
                    if (hasC) (*pGammaCharm)[id] = gam*(*pCharm)[id];
                }
                for (int ddx = 0; ddx < nMoms; ddx++)
                {
                    const unsigned int tdx = (tSrci*nMoms + ddx)*gammas.size() + sdx;
                    const auto &M = srcMat[ddx][tSrci];
                    auto packB = [&](const std::vector<FermionField> &gammaSlices)
                    {
                        for (int id2 = 0; id2 < nDil; ++id2)
                        {
                            if (snkZeroMom[ddx])
                            {
                                packField(gammaSlices[id2], blasBh + id2*blasK);
                            }
                            else
                            {
                                chi = snkPhase[ddx]*gammaSlices[id2];
                                packField(chi, blasBh + id2*blasK);
                            }
                        }
                    };
                    if (hasL)
                    {
                        packB(*pGammaLight);
                        runGemm(lightAd, lightBd, lightCd);
                        acceleratorCopyFromDevice((void *)blasCllh, (void *)hostC.data(), nLightBatch*blockSize*sizeof(BlasScalar));
                        llResults[tdx].corr[tSnk] = traceCM(hostC.data(), M);
                        if (hasC)
                        {
                            clResults[tdx].corr[tSnk] = traceCM(hostC.data() + blockSize, M);
                        }
                    }
                    if (hasC)
                    {
                        packB(*pGammaCharm);
                        runGemm(charmAd, charmBd, charmCd);
                        acceleratorCopyFromDevice((void *)blasCcch, (void *)(hostC.data() + 2*blockSize), blockSize*sizeof(BlasScalar));
                        ccResults[tdx].corr[tSnk] = traceCM(hostC.data() + 2*blockSize, M);
                    }
                }
            }
            stopTimer("computation");
        }
        if (charmSourceOffset >= 0) {
            charmReader.close();
        }
        if (lightSourceOffset >= 0) {
            lightReader.close();
        }
    }
    // each rank holds the partial sums over its own sub-volume (zero for the other timeslices)
    auto mergeResultCorr = [&](std::vector<Result> &results)
    {
        startTimer("result merge");
        for (auto &result : results)
        {
            gridHD->GlobalSumVector(result.corr.data(), static_cast<int>(result.corr.size()));
        }
        stopTimer("result merge");
    };
    startTimer("results gather/io");
    LOG(Message) << "Writing results to " << par().output << std::endl;
    if (hasL) {
        mergeResultCorr(llResults);

        saveResult(par().output+"_ll", "llMeson", llResults);
        auto &llOut = envGet(HadronsSerializable, getName()+"_ll");
        llOut = llResults;

        if (hasC) {
            mergeResultCorr(clResults);

            saveResult(par().output+"_cl", "clMeson", clResults);
            auto &clOut = envGet(HadronsSerializable, getName()+"_cl");
            clOut = clResults;
        }
    }

    if (hasC) {
        mergeResultCorr(ccResults);

        saveResult(par().output+"_cc", "ccMeson", ccResults);
        auto &ccOut = envGet(HadronsSerializable, getName()+"_cc");
        ccOut = ccResults;
    }
    stopTimer("results gather/io");
}

END_MODULE_NAMESPACE

END_HADRONS_NAMESPACE

#endif // Hadrons_MDistil_UnsmearedMeson_hpp_
