#ifndef Hadrons_MDistil_SmearedMeson_hpp_
#define Hadrons_MDistil_SmearedMeson_hpp_

#include <Hadrons/Global.hpp>
#include <Hadrons/Module.hpp>
#include <Hadrons/ModuleFactory.hpp>
#include <Hadrons/Serialization.hpp>
#include <Hadrons/NamedTensor.hpp>
#include <Hadrons/Modules/MDistil/Base.hpp>

BEGIN_HADRONS_NAMESPACE
BEGIN_MODULE_NAMESPACE(MDistil)

// Exact-distillation meson two-point functions from native, on-disk
// PerambIndexTensor partitions and pre-existing rho-rho meson-field files:
//
//   C(tSnk, tSrc) = Tr[ tau_1(tSnk,tSrc)^dag Phi_snk(tSnk) tau_2(tSnk,tSrc) Phi_src(tSrc) ]
//
// with Phi_src = M(rho,rho; RhoRhoField, p) and Phi_snk = (Gamma x 1) M(rho,rho; RhoRhoSinkField, -p).
// RhoRhoSinkField must have identity spin structure (normally "Identity"); for zero sink momentum
// Phi_snk = Gamma x 1 exactly and no sink field is read, so RhoRhoSinkField may be left empty.
class SmearedMesonPar: Serializable
{
public:
    GRID_SERIALIZABLE_CLASS_MEMBERS(SmearedMesonPar,
                                    std::string,               output,
                                    std::string,               RhoRhoStem,
                                    std::string,               RhoRhoField,
                                    std::string,               RhoRhoSinkField,
                                    std::string,               perambStemC,
                                    std::string,               perambStemL,
                                    std::string,               noisePol,
                                    std::vector<unsigned int>, tSrcs,
                                    std::string,               gammas,
                                    std::vector<std::string>,  moms);
};

template <typename FImpl>
class TSmearedMeson: public Module<SmearedMesonPar>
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

    TSmearedMeson(const std::string name);
    virtual ~TSmearedMeson(void) {};
    virtual std::vector<std::string> getInput(void);
    virtual std::vector<std::string> getOutput(void);
    virtual void setup(void);
    virtual void execute(void);
};

MODULE_REGISTER_TMP(SmearedMeson, TSmearedMeson<FIMPL>, MDistil);

template <typename FImpl>
TSmearedMeson<FImpl>::TSmearedMeson(const std::string name)
: Module<SmearedMesonPar>(name)
{}

template <typename FImpl>
std::vector<std::string> TSmearedMeson<FImpl>::getInput(void)
{
    return {par().noisePol};
}

template <typename FImpl>
std::vector<std::string> TSmearedMeson<FImpl>::getOutput(void)
{
    return {getName()+"_ll", getName()+"_cl", getName()+"_cc"};
}

template <typename FImpl>
void TSmearedMeson<FImpl>::setup(void)
{
    envCreate(HadronsSerializable, getName()+"_ll", 1, 0);
    envCreate(HadronsSerializable, getName()+"_cl", 1, 0);
    envCreate(HadronsSerializable, getName()+"_cc", 1, 0);
}

template <typename FImpl>
void TSmearedMeson<FImpl>::execute(void)
{
    if (par().perambStemL.empty() && par().perambStemC.empty())
    {
        HADRONS_ERROR(Argument, "at least one of perambStemL and perambStemC must be set");
    }
    if (par().RhoRhoStem.empty() || par().RhoRhoField.empty())
    {
        HADRONS_ERROR(Argument, "RhoRhoStem and RhoRhoField must be set");
    }
    if (par().moms.empty())
    {
        HADRONS_ERROR(Argument, "moms must list the source momenta to contract");
    }
    if (par().tSrcs.empty())
    {
        HADRONS_ERROR(Argument, "tSrcs must list at least one source time");
    }

    GridCartesian *grid = envGetGrid(FermionField);
    const unsigned int nT = env().getDim(Tdir);
    const std::string traj = std::to_string(vm().getTrajectory());

    LOG(Message) << "gammas = '" << par().gammas << "'" << std::endl;
    std::vector<Gamma::Algebra> gammas = strToVec<Gamma::Algebra>(par().gammas);

    if (gammas.empty())
    {
        HADRONS_ERROR(Argument, "gammas must contain at least one sink gamma");
    }

    const std::vector<unsigned int> tSrcs = par().tSrcs;
    if (*std::max_element(tSrcs.begin(), tSrcs.end()) >= nT)
    {
        HADRONS_ERROR(Range, "all tSrcs must be smaller than nT");
    }

    // The noise policy supplies the native file dimensions.  Exact
    // distillation means every source LapH-spin degree of freedom is a column
    // of tau: one noise vector, nDL == nVec, and full spin dilution.
    auto &dilNoise = envGet(DistillationNoise<FImpl>, par().noisePol);
    const unsigned int nVec = dilNoise.getNl();
    const unsigned int nDL = dilNoise.dilutionSize(DistillationNoise<FImpl>::Index::l);
    const unsigned int nDS = dilNoise.dilutionSize(DistillationNoise<FImpl>::Index::s);
    const unsigned int nNoise = dilNoise.size();
    if (nDL != nVec || nNoise != 1 || nDS != Ns)
    {
        HADRONS_ERROR(Implementation, "SmearedMeson currently requires exact, fully diluted noise");
    }
    const bool hasL = !par().perambStemL.empty();
    const bool hasC = !par().perambStemC.empty();
    const unsigned int nLS = nVec*Ns;
    using Matrix = Eigen::Matrix<Complex, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    using SpinMatrix = Eigen::Matrix<Complex, Ns, Ns, Eigen::RowMajor>;

    // momenta: source p and sink -p
    const unsigned int nMoms = par().moms.size();
    std::vector<std::string>      srcMoms, snkMoms;
    std::vector<std::vector<int>> pSnks;
    std::vector<char>             snkZeroMom;
    for (const auto &momSrc: par().moms)
    {
        const auto pSrc = strToVec<int>(momSrc);
        if (pSrc.size() != static_cast<size_t>(grid->Nd() - 1))
        {
            HADRONS_ERROR(Size, "each momentum must have Nd-1 components");
        }
        std::string srcMom, snkMom;
        std::vector<int> pSnk;
        bool zero = true;
        for (unsigned int mu = 0; mu < pSrc.size(); ++mu)
        {
            srcMom += std::to_string(pSrc[mu]) + (mu + 1 == pSrc.size() ? "" : "_");
            snkMom += std::to_string(-pSrc[mu]) + (mu + 1 == pSrc.size() ? "" : "_");
            pSnk.push_back(-pSrc[mu]);
            zero = zero && (pSrc[mu] == 0);
        }
        srcMoms.push_back(srcMom);
        snkMoms.push_back(snkMom);
        pSnks.push_back(pSnk);
        snkZeroMom.push_back(zero);
        if (!zero && par().RhoRhoSinkField.empty())
        {
            HADRONS_ERROR(Argument, "non-zero momentum " + srcMom + " requires RhoRhoSinkField (normally Identity)");
        }
    }

    // sink gammas as Ns x Ns matrices, G(is,js) = (Gamma e_js)(is)
    std::vector<SpinMatrix> gammaMat(gammas.size());
    for (unsigned int sdx = 0; sdx < gammas.size(); ++sdx)
    {
        Gamma gam(gammas[sdx]);
        for (unsigned int js = 0; js < Ns; ++js)
        {
            SpinVector e;
            e = Zero();
            e()(js)() = Complex(1., 0.);
            auto ge = gam*e();
            for (unsigned int is = 0; is < Ns; ++is)
            {
                gammaMat[sdx](is, js) = ge(is)();
            }
        }
    }

    // distribute the (tSrc, tSnk) pairs over all ranks in contiguous blocks; no lattice data is
    // involved, so every rank can work on any pair, and contiguous blocks keep the number of
    // perambulator files each rank reads small
    const unsigned int nRanks = grid->RankCount();
    const unsigned int myRank = grid->ThisRank();
    const unsigned int nTask  = tSrcs.size()*nT;
    const unsigned int chunk  = (nTask + nRanks - 1)/nRanks;
    const unsigned int task0  = std::min(nTask, myRank*chunk);
    const unsigned int task1  = std::min(nTask, task0 + chunk);
    LOG(Message) << "rank " << myRank << " computes (tSrc,tSnk) pairs " << task0 << " to " << task1
                 << " of " << nTask << std::endl;

    auto loadPeramb = [&](const std::string &stem, PerambIndexTensor &p, const unsigned int tSrc)
    {
        const std::string filename = stem + "." + traj + "/iDT_" + std::to_string(tSrc) + "." + traj;
        LOG(Message) << "reading " << filename << ".h5" << std::endl;
        p.read(filename);
        if (p.MetaData.timeDilutionIndex != static_cast<int>(tSrc))
        {
            HADRONS_ERROR(Io, "perambulator time-dilution index does not match its filename");
        }
    };
    // tau(iVec*Ns + iSpin, jVec*Ns + jSpin) = <v_iVec(tSnk)| D^-1 rho_(jVec,jSpin) >_iSpin
    auto makeTau = [&](PerambIndexTensor &p, const unsigned int tSnk, Matrix &tau)
    {
        tau.resize(nLS, nLS);
        for (unsigned int iVec = 0; iVec < nVec; ++iVec)
        for (unsigned int jVec = 0; jVec < nVec; ++jVec)
        for (unsigned int jSpin = 0; jSpin < Ns; ++jSpin)
        {
            auto &spin = p.tensor(tSnk, iVec, jVec, 0, jSpin)();
            for (unsigned int iSpin = 0; iSpin < Ns; ++iSpin)
            {
                tau(iVec*Ns + iSpin, jVec*Ns + jSpin) = spin(iSpin)();
            }
        }
    };
    auto fieldPath = [&](const std::string &gamma, const std::string &mom)
    {
        return par().RhoRhoStem + "rho-rho." + traj + "/" + gamma + "_p" + mom + ".h5";
    };
    auto checkSize = [&](const Matrix &m, const std::string &what)
    {
        if (m.rows() != nLS || m.cols() != nLS)
        {
            HADRONS_ERROR(Size, what + " rho-rho matrix is incompatible with perambulator LapH-spin dimension");
        }
    };

    // sink fields at -p for the sink times of this rank (only for non-zero momenta)
    std::vector<std::map<unsigned int, Matrix>> snkMat(nMoms);
    {
        std::vector<std::vector<int>> snkTVec;
        for (unsigned int task = task0; task < task1; ++task)
        {
            const int tSnk = task % nT;
            std::vector<int> diag = {tSnk, tSnk};
            if (std::find(snkTVec.begin(), snkTVec.end(), diag) == snkTVec.end())
            {
                snkTVec.push_back(diag);
            }
        }
        startTimer("MesonField IO");
        for (unsigned int ddx = 0; ddx < nMoms; ++ddx)
        {
            if (snkZeroMom[ddx] || snkTVec.empty())
            {
                continue;
            }
            TimerArray timer;
            ContractionDistilMesonField<ComplexD, ComplexF> field(fieldPath(par().RhoRhoSinkField, snkMoms[ddx]), nT, timer, snkTVec);
            for (auto &diag: snkTVec)
            {
                snkMat[ddx][diag[0]] = field(diag[0], diag[0], diag[0]);
                checkSize(snkMat[ddx][diag[0]], "sink");
            }
        }
        stopTimer("MesonField IO");
    }

    std::vector<Result> ll, cl, cc;
    const unsigned int nResult = tSrcs.size()*nMoms*gammas.size();
    if (hasL) ll.resize(nResult);
    if (hasL && hasC) cl.resize(nResult);
    if (hasC) cc.resize(nResult);
    for (unsigned int tSrci = 0; tSrci < tSrcs.size(); ++tSrci)
    for (unsigned int ddx = 0; ddx < nMoms; ++ddx)
    for (unsigned int sdx = 0; sdx < gammas.size(); ++sdx)
    {
        const unsigned int resultIndex = (tSrci*nMoms + ddx)*gammas.size() + sdx;
        std::stringstream gammaName;
        gammaName << gammas[sdx];
        auto initResult = [&](Result &r)
        {
            r.gammaSrc = par().RhoRhoField;
            r.gammaSnk = gammaName.str();
            r.momSrc = srcMoms[ddx];
            r.momSnk = snkMoms[ddx];
            r.tSrc = tSrcs[tSrci];
            r.corr.assign(nT, Complex(0., 0.));
        };
        if (hasL) initResult(ll[resultIndex]);
        if (hasL && hasC) initResult(cl[resultIndex]);
        if (hasC) initResult(cc[resultIndex]);
    }

    // P(s', s) = sum_{iVec, c} Y(iVec*Ns + s', c) Z(c, iVec*Ns + s), so that
    // Tr[(Gamma x 1) Y Z] = Tr[G P]
    auto spinBlockTrace = [&](const Matrix &Y, const Matrix &Z)
    {
        SpinMatrix P = SpinMatrix::Zero();
        for (unsigned int iVec = 0; iVec < nVec; ++iVec)
        {
            P += Y.middleRows(iVec*Ns, Ns)*Z.middleCols(iVec*Ns, Ns);
        }
        return P;
    };

    PerambIndexTensor perambL(nT, nVec, nDL, nNoise, nDS), perambC(nT, nVec, nDL, nNoise, nDS);
    int loadedTSrci = -1;
    std::vector<Matrix> srcMat(nMoms);
    Matrix tauL, tauC, ZL, ZC, YL, YC;
    for (unsigned int task = task0; task < task1; ++task)
    {
        const unsigned int tSrci = task / nT;
        const unsigned int tSnk  = task % nT;
        const unsigned int tSrc  = tSrcs[tSrci];

        // perambulators and source fields of this source time
        if (static_cast<int>(tSrci) != loadedTSrci)
        {
            startTimer("perambulator IO");
            if (hasL) loadPeramb(par().perambStemL, perambL, tSrc);
            if (hasC) loadPeramb(par().perambStemC, perambC, tSrc);
            stopTimer("perambulator IO");
            startTimer("MesonField IO");
            std::vector<std::vector<int>> srcTVec = {{static_cast<int>(tSrc), static_cast<int>(tSrc)}};
            for (unsigned int ddx = 0; ddx < nMoms; ++ddx)
            {
                TimerArray timer;
                ContractionDistilMesonField<ComplexD, ComplexF> field(fieldPath(par().RhoRhoField, srcMoms[ddx]), nT, timer, srcTVec);
                srcMat[ddx] = field(tSrc, tSrc, tSrc);
                checkSize(srcMat[ddx], "source");
            }
            stopTimer("MesonField IO");
            loadedTSrci = tSrci;
        }

        startTimer("contraction");
        if (hasL) makeTau(perambL, tSnk, tauL);
        if (hasC) makeTau(perambC, tSnk, tauC);
        for (unsigned int ddx = 0; ddx < nMoms; ++ddx)
        {
            const Matrix &S = srcMat[ddx];
            // Z = Phi_src tau_1^dag, Y = M_snk tau_2
            if (hasL) ZL.noalias() = S*tauL.adjoint();
            if (hasC) ZC.noalias() = S*tauC.adjoint();
            if (snkZeroMom[ddx])
            {
                if (hasL) YL = tauL;
                if (hasC) YC = tauC;
            }
            else
            {
                const Matrix &M = snkMat[ddx].at(tSnk);
                if (hasL) YL.noalias() = M*tauL;
                if (hasC) YC.noalias() = M*tauC;
            }
            SpinMatrix Pll, Pcl, Pcc;
            if (hasL) Pll = spinBlockTrace(YL, ZL);
            if (hasL && hasC) Pcl = spinBlockTrace(YL, ZC);
            if (hasC) Pcc = spinBlockTrace(YC, ZC);
            for (unsigned int sdx = 0; sdx < gammas.size(); ++sdx)
            {
                const unsigned int resultIndex = (tSrci*nMoms + ddx)*gammas.size() + sdx;
                const SpinMatrix &G = gammaMat[sdx];
                if (hasL) ll[resultIndex].corr[tSnk] = (G*Pll).trace();
                if (hasL && hasC) cl[resultIndex].corr[tSnk] = (G*Pcl).trace();
                if (hasC) cc[resultIndex].corr[tSnk] = (G*Pcc).trace();
            }
        }
        stopTimer("contraction");
    }

    auto reduceAndSave = [&](std::vector<Result> &results, const std::string &suffix, const std::string &tag)
    {
        // every (tSrc, tSnk) pair was computed by exactly one rank
        for (auto &r: results)
        {
            grid->GlobalSumVector(r.corr.data(), static_cast<int>(r.corr.size()));
        }
        saveResult(par().output + suffix, tag, results);
    };
    startTimer("results io");
    if (hasL)
    {
        reduceAndSave(ll, "_ll", "llSmearedMeson");
        envGet(HadronsSerializable, getName()+"_ll") = ll;
    }
    if (hasL && hasC)
    {
        reduceAndSave(cl, "_cl", "clSmearedMeson");
        envGet(HadronsSerializable, getName()+"_cl") = cl;
    }
    if (hasC)
    {
        reduceAndSave(cc, "_cc", "ccSmearedMeson");
        envGet(HadronsSerializable, getName()+"_cc") = cc;
    }
    stopTimer("results io");
}

END_MODULE_NAMESPACE
END_HADRONS_NAMESPACE

#endif
