#ifndef Hadrons_MDistil_DtoKpiTree_hpp_
#define Hadrons_MDistil_DtoKpiTree_hpp_

#include <Hadrons/Global.hpp>
#include <Hadrons/Module.hpp>
#include <Hadrons/ModuleFactory.hpp>
#include <Hadrons/TimerArray.hpp>
#include <Hadrons/Serialization.hpp>
#include <Hadrons/Modules/MDistil/Base.hpp>

BEGIN_HADRONS_NAMESPACE

/*************************************************************************
 *                         DtoKpiTree                                    *
 * Computes the following diagram:                                       * 
 *                                                                       * 
 *                                                                       * 
 *           ______ v1   v3 ______                                       * 
 *          /      g12 x g34      \                                      * 
 *         /        v5   v4        \                                     * 
 *        /          \      \______ M(rho3,rho4)                         * 
 *  M(rho1,rho2)      \                                                  * 
 *        \            \__________                                       * 
 *         \                      \                                      * 
 *          \______________________ M(phi2,rho5)                         * 
 *                                                                       * 
 *                                                                       * 
 *  D(t=tD)           H_W(t)           tKpi                              * 
 *                                                                       * 
 *  Sresults : colour singlet bilinears in Hamiltonian                   *
 *             -> two colour traces                                      *
 *  Rresults : colour rearranged bilinears in Hamiltonian                *
 *             -> one colour trace                                       *
 *                                                                       *
 *  Optionally (gammasDtoP non-empty) also the D -> P bilinear           *
 *  three-point function, a by-product of the same D-side object:        *
 *                                                                       *
 *           ______ v1 g v5 ______                                       *
 *          /                     \                                      *
 *  M(rho1,rho2)                   M(phi2,rho5)                          *
 *          \_____________________/                                      *
 *                                                                       *
 *  D(t=tD)        J(t)            P(tKpi)                               *
 *                                                                       *
 *  Dresults : sum_x e^{i momH.x} tr[ conj(phi_c) g phi_l ... ]          *
 *             with g = g5 Gamma for the physical current cbar Gamma q   *
 *             (g5-hermiticity of the backward charm line)               *
 *             with momH = -(momD + momP), i.e. all momentum labels      *
 *             (meson-field convention e^{ipx}) sum to zero              *
 *                                                                       *
 *************************************************************************/
BEGIN_MODULE_NAMESPACE(MDistil)

typedef std::pair<Gamma::Algebra, Gamma::Algebra> GammaPair;

class DtoKpiTreePar: Serializable
{
public:
    GRID_SERIALIZABLE_CLASS_MEMBERS(DtoKpiTreePar,
                                    std::string,               output,          // file stem for the out file
                                    std::string,               RhoRhoStem,      // file stem for the rho-rho MFs
                                    std::string,               RhoPhiStem,      // file stem for the rho-phi MFs
                                    std::string,               RhoRhoField,     // M(rho,rho) meson field for the Kpi
                                    std::string,               RhoPhiField,     // M(rho,phi) meson field for the Kpi
                                    std::string,               DMesonField,     // M(rho,rho) meson field for the D
                                    std::string,               vectorStemC,     // charm
                                    std::string,               vectorStemL,     // SU(3) light
                                    int,                       readRaw3DField,  // read raw perambulator output (1) or converted files (0) 
                                    std::string,               rawTimeSources,  // time sources of the raw data
                                    std::string,               noisePol,        // noise policy of v1 - assert compatibility with M(rho,rho) 
                                    std::vector<unsigned int>, tDs,             // times of D meson
                                    std::vector<unsigned int>, tKpis,           // times of Kpi mesons
                                    std::string,               gammas,          // list of space-separated pairs of gamma matrices (g12 g34)
                                    std::string,               momHw,           // momentum injected into Hw
                                    std::vector<std::string>,  momsD,           // list of momenta of incoming D meson
                                    std::vector<std::string>,  momsKpi,         // list of possible momenta of final states (if empty, will assume all up to P^2=4
                                    std::string,               gammasDtoP,      // space-separated gammas of the D->P current (empty: no D->P output); P momenta = all 33 with P^2 <= 4, current projected on momH = -(momD+momP)
                                    int,                       skipKpi,         // only compute the D->P output (1) or also the K-pi outputs (0)
                                   );
};

template <typename FImpl>
class TDtoKpiTree: public Module<DtoKpiTreePar>
{
public:
    FERM_TYPE_ALIASES(FImpl,);
    class Result: Serializable
    {
    public:
        GRID_SERIALIZABLE_CLASS_MEMBERS(Result,
                                        std::string,          gammaD,
                                        std::string,          gammaKpi_rhorho,
                                        std::string,          gammaKpi_rhophi,
                                        std::string,          gammaHw,
                                        std::string,          momD,
                                        std::string,          momKpi_rhorho,
                                        std::string,          momKpi_rhophi,
                                        std::string,          momHw,
                                        unsigned int,         tD,
                                        unsigned int,         tKpi,
                                        std::vector<Complex>, corr);
    };
    class ResultDtoP: Serializable
    {
    public:
        GRID_SERIALIZABLE_CLASS_MEMBERS(ResultDtoP,
                                        std::string,          gammaD,
                                        std::string,          gammaP,
                                        std::string,          gammaH,
                                        std::string,          momD,
                                        std::string,          momP,
                                        std::string,          momH,
                                        unsigned int,         tD,
                                        unsigned int,         tP,
                                        std::vector<Complex>, corr);
    };
    // constructor
    TDtoKpiTree(const std::string name);
    // destructor
    virtual ~TDtoKpiTree(void) {};
    // dependency relation
    virtual std::vector<std::string> getInput(void);
    virtual std::vector<std::string> getOutput(void);
    // setup
    virtual void setup(void);
    // execution
    virtual void execute(void);
};

MODULE_REGISTER_TMP(DtoKpiTree, TDtoKpiTree<FIMPL>, MDistil);

/******************************************************************************
 *                 TDtoKpiTree implementation                             *
 ******************************************************************************/
// constructor /////////////////////////////////////////////////////////////////
template <typename FImpl>
TDtoKpiTree<FImpl>::TDtoKpiTree(const std::string name)
: Module<DtoKpiTreePar>(name)
{}

// dependencies/products ///////////////////////////////////////////////////////
template <typename FImpl>
std::vector<std::string> TDtoKpiTree<FImpl>::getInput(void)
{
    std::vector<std::string> in = {par().noisePol};
    
    return in;
}

template <typename FImpl>
std::vector<std::string> TDtoKpiTree<FImpl>::getOutput(void)
{
    std::vector<std::string> out = {getName()+"_singlet",getName()+"_rearranged",getName()+"_DtoP"};
    
    return out;
}

// setup ///////////////////////////////////////////////////////////////////////
template <typename FImpl>
void TDtoKpiTree<FImpl>::setup(void)
{
    GridCartesian * gridHD = envGetGrid(FermionField);
    GridCartesian * gridLD = envGetSliceGrid(FermionField,gridHD->Nd() -1);
    
    envTmp   (PropagatorField,   "prop3dtmp"     ,1, gridLD);
    envTmp   (PropagatorField,   "prop3dtmpT"    ,1, gridLD);
    envTmp   (ComplexField,      "MColour"       ,1, gridLD);

    auto &dilNoise = envGet(DistillationNoise<FImpl>, par().noisePol);
    int nDL = dilNoise.dilutionSize(DistillationNoise<FImpl>::Index::l);        
    int nDS = dilNoise.dilutionSize(DistillationNoise<FImpl>::Index::s);     
    int nDil = nDL * nDS;

    envTmp(std::vector<FermionField>, "charmSlices", 1, nDil, gridLD);
    envTmp(std::vector<FermionField>, "lightSlices", 1, nDil, gridLD);

    if (par().readRaw3DField == 0)
    {
        GridCartesian * gridDD = getDilutionGrid(gridHD, gridLD, nDil);

        envTmp(FermionField,    "fermionDDtmp" ,1, gridDD);
    }

    envCreate(HadronsSerializable, getName()+"_singlet", 1, 0);
    envCreate(HadronsSerializable, getName()+"_rearranged", 1, 0);
    envCreate(HadronsSerializable, getName()+"_DtoP", 1, 0);
}

// execution ///////////////////////////////////////////////////////////////////
template <typename FImpl>
void TDtoKpiTree<FImpl>::execute(void)
{
    if (par().vectorStemC.empty() || par().vectorStemL.empty())
    {
        HADRONS_ERROR(Argument, "DtoKpiTree requires both vectorStemC and vectorStemL");
    }

    // general grid setup
    GridCartesian * gridHD = envGetGrid(FermionField);
    GridCartesian * gridLD = envGetSliceGrid(FermionField,gridHD->Nd() -1);
    int nT=env().getDim(Tdir);

    std::vector<std::string> Dmoms, Kpilist;
    std::map<std::string, std::vector<std::vector<std::string>>> Kpimoms;
    int nMoms = 0;

    if (par().momsKpi.empty()) 
    {
        LOG(Message) << "You have not specified any K-pi momenta, so all possible combinations up to P^2 = 4 will be listed." << std::endl;
    }
    else
    {
        LOG(Message) << "Using " << par().momsKpi.size() << " possible K-pi momenta provided." << std::endl;
    }
    LOG(Message) << "WARNING: Assuming ordering s + ns*(l + nl*t) in DilutedNoise.hpp. This code will break when this changes!" << std::endl;

    for (auto dmom : par().momsD)
    {
        std::vector<int> dmomI = strToVec<int>(dmom);
        std::string dstr = std::to_string(dmomI[0]) + "_" + std::to_string(dmomI[1]) + "_" + std::to_string(dmomI[2]);
        Dmoms.push_back(dstr);
        // if no momsKpi given, loop over all possible combinations up to P^2 = 4
        std::vector<std::vector<std::string>> Kpims;
        if (par().momsKpi.empty())
        {
            for (int i = -2; i <= 2; i++)
            {
                for (int j = -2; j <= 2; j++)
                {
                    for (int k = -2; k <= 2; k++)
                    {
                        int Kpi1P2 = i*i + j*j + k*k;
                        if (Kpi1P2 <= 4)
                        {
                            std::string Kpimom1 = std::to_string(i) + "_" + std::to_string(j) + "_" + std::to_string(k);
                            // all meson fields carry e^{+ipx}: the labels of D, rho-rho and rho-phi sum to zero
                            int o(-dmomI[0]-i), p(-dmomI[1]-j), q(-dmomI[2]-k);
                            int Kpi2P2 = o*o + p*p + q*q;
                            if ((std::abs(o) <= 2) && (std::abs(p) <= 2) && (std::abs(q) <= 2) && (Kpi2P2 <= 4))
                            {
                                std::string Kpimom2 = std::to_string(o) + "_" + std::to_string(p) + "_" + std::to_string(q);
                                std::vector<std::string> Kpis = {Kpimom1, Kpimom2};
                                Kpims.push_back(Kpis);
                                if (std::find(Kpilist.begin(), Kpilist.end(), Kpimom1) == Kpilist.end())
                                {
                                    Kpilist.push_back(Kpimom1);
                                }
                                if (std::find(Kpilist.begin(), Kpilist.end(), Kpimom2) == Kpilist.end())
                                {
                                    Kpilist.push_back(Kpimom2);
                                }
                                nMoms++;
                            }
                        }
                    }
                }
            }
        }
        else
        {
            for (auto kmom : par().momsKpi) 
            {
                std::vector<int> kmomI = strToVec<int>(kmom);
                std::string Kpimom1 = std::to_string(kmomI[0]) + "_" + std::to_string(kmomI[1]) + "_" + std::to_string(kmomI[2]);
                int Kpi1P2 = kmomI[0]*kmomI[0] + kmomI[1]*kmomI[1] + kmomI[2]*kmomI[2];
                // all meson fields carry e^{+ipx}: the labels of D, rho-rho and rho-phi sum to zero
                int o(-dmomI[0]-kmomI[0]), p(-dmomI[1]-kmomI[1]), q(-dmomI[2]-kmomI[2]);
                int Kpi2P2 = o*o + p*p + q*q;
                if ((std::abs(o) <= 2) && (std::abs(p) <= 2) && (std::abs(q) <= 2) && (Kpi2P2 <= 4))
                {
                    std::string Kpimom2 = std::to_string(o) + "_" + std::to_string(p) + "_" + std::to_string(q);
                    std::vector<std::string> Kpis = {Kpimom1, Kpimom2};
                    Kpims.push_back(Kpis);
                    if (std::find(Kpilist.begin(), Kpilist.end(), Kpimom1) == Kpilist.end())
                    {
                        Kpilist.push_back(Kpimom1);
                    }
                    if (std::find(Kpilist.begin(), Kpilist.end(), Kpimom2) == Kpilist.end())
                    {
                        Kpilist.push_back(Kpimom2);
                    }
                    nMoms++;
                }
            }
        }
        Kpimoms.try_emplace(dstr, Kpims);
        LOG(Message) << "Will calculate " << Kpims.size() << " K-pi final state combinations for D meson momentum = " + dmom << std::endl;
    }

    // D->P: the P is the rho-phi meson field at every momentum with P^2 <= 4 (all components in [-2,2]),
    // for every D momentum; the current is projected on the fly onto momH = -(momD + momP), which
    // needs no meson field and is therefore not restricted to P^2 <= 4
    const bool doKpi  = (par().skipKpi == 0);
    std::vector<Gamma::Algebra> gammasDtoP;
    if (!par().gammasDtoP.empty())
    {
        gammasDtoP = strToVec<Gamma::Algebra>(par().gammasDtoP);
    }
    const bool doDtoP = !gammasDtoP.empty();
    if (!doKpi && !doDtoP)
    {
        HADRONS_ERROR(Argument, "skipKpi = 1 requires a non-empty gammasDtoP");
    }
    std::vector<std::pair<std::string, std::string>> dPList;
    if (doDtoP)
    {
        std::vector<std::string> Pmoms;
        for (int i = -2; i <= 2; i++)
        for (int j = -2; j <= 2; j++)
        for (int k = -2; k <= 2; k++)
        {
            if (i*i + j*j + k*k <= 4)
            {
                Pmoms.push_back(std::to_string(i) + "_" + std::to_string(j) + "_" + std::to_string(k));
            }
        }
        for (auto &dmom : Dmoms)
        {
            for (auto &pmom : Pmoms)
            {
                dPList.push_back(std::make_pair(dmom, pmom));
            }
        }
        LOG(Message) << "Will calculate " << dPList.size() << " D->P momentum combinations for "
                     << gammasDtoP.size() << " currents" << std::endl;
    }
    // momentum label "a_b_c" -> {a,b,c}
    auto momLabelToVec = [](std::string label)
    {
        std::replace(label.begin(), label.end(), '_', ' ');
        return strToVec<int>(label);
    };
    // current momentum such that all momentum labels sum to zero
    auto momHLabel = [&](const std::string &dmom, const std::string &pmom)
    {
        std::vector<int> d = momLabelToVec(dmom), p = momLabelToVec(pmom);
        return std::to_string(-d[0]-p[0]) + "_" + std::to_string(-d[1]-p[1]) + "_" + std::to_string(-d[2]-p[2]);
    };

    std::vector<unsigned int> tKpis = par().tKpis; 
    for(auto tKpi : tKpis)
    {
        if(tKpi>=nT)
        {
            HADRONS_ERROR(Range, "all tKpis must be smaller than nT");
        }
    }

    std::vector<unsigned int> tDs = par().tDs;
    for(auto tD : tDs)
    {
        if(tD>=nT)
        {
            HADRONS_ERROR(Range, "all tDs must be smaller than nT");
        }
    }

    // read only the rho-rho meson-field diagonals needed by this job
    std::string DGamma      = par().DMesonField;
    std::string RhoRhoGamma = par().RhoRhoField;
    std::string RhoPhiGamma = par().RhoPhiField;
    std::map<std::string, std::string> rhoRhoPaths;
    std::map<std::string, std::vector<unsigned int>> rhoRhoTimes;
    auto addRhoRhoTimes = [&](const std::string &key, const std::string &path,
                              const std::vector<unsigned int> &times)
    {
        rhoRhoPaths[key] = path;
        auto &stored = rhoRhoTimes[key];
        for (auto t : times)
        {
            if (std::find(stored.begin(), stored.end(), t) == stored.end())
            {
                stored.push_back(t);
            }
        }
    };
    for (auto dmom : Dmoms)
    {
        std::string key = DGamma + "_p" + dmom;
        std::string mfPath = par().RhoRhoStem + "rho-rho." + std::to_string(vm().getTrajectory()) + "/" + key + ".h5";
        addRhoRhoTimes(key, mfPath, tDs);
    }
    if (doKpi)
    {
        for (auto kmom : Kpilist)
        {
            std::string key = RhoRhoGamma + "_p" + kmom;
            std::string mfPath = par().RhoRhoStem + "rho-rho." + std::to_string(vm().getTrajectory()) + "/" + key + ".h5";
            addRhoRhoTimes(key, mfPath, tKpis);
        }
    }

    std::map<std::string, ContractionDistilMesonField<ComplexD,ComplexF>> RhoRhoMesonMFs;
    startTimer("MesonField IO");
    for (auto &entry : rhoRhoPaths)
    {
        std::vector<std::vector<int>> tVec;
        for (auto t : rhoRhoTimes.at(entry.first))
        {
            tVec.push_back({static_cast<int>(t), static_cast<int>(t)});
        }
        LOG(Message) << "reading " << entry.second << " for " << tVec.size() << " diagonal time slices" << std::endl;
        TimerArray timer;
        RhoRhoMesonMFs.try_emplace(entry.first, ContractionDistilMesonField<ComplexD,ComplexF>(entry.second, nT, timer, tVec));
    }
    stopTimer("MesonField IO");

    // noise class -- assert they are identical and an "exact distillation" policy
    auto &dilNoise = envGet(DistillationNoise<FImpl>, par().noisePol);
    int nNoise = dilNoise.size(); 
    if(nNoise>1)
    {
        HADRONS_ERROR(Implementation, "DtoKpiTree only implemented for exact distillation");
    }
    int nDL = dilNoise.dilutionSize(DistillationNoise<FImpl>::Index::l);        
    int nDS = dilNoise.dilutionSize(DistillationNoise<FImpl>::Index::s);        
    int nDT = dilNoise.dilutionSize(DistillationNoise<FImpl>::Index::t);        

    std::vector<GammaPair> gammas = strToVec<GammaPair>(par().gammas);

    std::vector<Result> Sresults, Rresults;
    int resultSize = doKpi ? gammas.size()*tDs.size()*tKpis.size()*nMoms : 0;
    Sresults.resize(resultSize);
    Rresults.resize(resultSize);
    LOG(Message) << "Results objects have gammas (" << gammas.size() << ") * tDs (" << tDs.size()
                 << ") * tKpis (" << tKpis.size() << ") * nMoms (" << nMoms << ") = " << resultSize << " size" << std::endl;
    std::vector<ResultDtoP> Dresults;
    const unsigned int nDtoP = dPList.size()*gammasDtoP.size();
    Dresults.resize(tDs.size()*tKpis.size()*nDtoP);
    if (doDtoP)
    {
        LOG(Message) << "D->P results objects have gammas (" << gammasDtoP.size() << ") * tDs (" << tDs.size()
                     << ") * tPs (" << tKpis.size() << ") * nMoms (" << dPList.size() << ") = " << Dresults.size()
                     << " size" << std::endl;
    }
    int counter = 0;
    for (unsigned int tDi = 0; tDi < tDs.size(); tDi++)
    {
        unsigned int tD = tDs[tDi];
        for (unsigned int tKpii = 0; tKpii < tKpis.size(); tKpii++)
        {
            unsigned int tKpi = tKpis[tKpii];
            if (tKpi == tD)
            {
                HADRONS_ERROR(Range, "tKpi must differ from tD");
            }
            // number of timeslices strictly between tD and tKpi along the shorter direction
            // (same convention as getTHIndex below)
            const int tDMinusTKpi = (static_cast<int>(tD) - static_cast<int>(tKpi) + nT) % nT;
            const int tKpiMinusTD = (static_cast<int>(tKpi) - static_cast<int>(tD) + nT) % nT;
            unsigned int size = (tDMinusTKpi < tKpiMinusTD) ? (tDMinusTKpi - 1) : (tKpiMinusTD - 1);
            if (doKpi)
            {
                for (unsigned int i = 0; i < nMoms*gammas.size(); i++)
                {
                    unsigned int ridx = counter*nMoms*gammas.size() + i;
                    Sresults[ridx].corr.assign(size, Complex(0.0, 0.0));
                    Rresults[ridx].corr.assign(size, Complex(0.0, 0.0));
                }
            }
            for (unsigned int i = 0; i < nDtoP; i++)
            {
                Dresults[counter*nDtoP + i].corr.assign(size, Complex(0.0, 0.0));
            }
            counter++;
        }
    }

    auto fillResultMetadata = [&]()
    {
        for (unsigned int tDi = 0; tDi < tDs.size(); tDi++)
        {
            unsigned int tD = tDs[tDi];
            for (unsigned int tKpii = 0; tKpii < tKpis.size(); tKpii++)
            {
                unsigned int tKpi = tKpis[tKpii];
                unsigned int rdx  = tDi*tKpis.size() + tKpii;
                unsigned int tdx  = rdx*nMoms*gammas.size();
                for (auto dmom : Dmoms)
                {
                    const auto &Kmoms = Kpimoms.at(dmom);
                    for (auto K : Kmoms)
                    {
                        std::string Kmom1 = K[0];
                        std::string Kmom2 = K[1];
                        for (auto gp : gammas)
                        {
                            std::stringstream gHw;
                            gHw << "(" << gp.first << " " << gp.second << ")";

                            Sresults[tdx].gammaHw         = gHw.str();
                            Sresults[tdx].gammaD          = DGamma;
                            Sresults[tdx].gammaKpi_rhorho = RhoRhoGamma;
                            Sresults[tdx].gammaKpi_rhophi = RhoPhiGamma;
                            Sresults[tdx].momD            = dmom;
                            Sresults[tdx].momKpi_rhorho   = Kmom1;
                            Sresults[tdx].momKpi_rhophi   = Kmom2;
                            Sresults[tdx].momHw           = par().momHw;
                            Sresults[tdx].tD              = tD;
                            Sresults[tdx].tKpi            = tKpi;

                            Rresults[tdx].gammaHw         = gHw.str();
                            Rresults[tdx].gammaD          = DGamma;
                            Rresults[tdx].gammaKpi_rhorho = RhoRhoGamma;
                            Rresults[tdx].gammaKpi_rhophi = RhoPhiGamma;
                            Rresults[tdx].momD            = dmom;
                            Rresults[tdx].momKpi_rhorho   = Kmom1;
                            Rresults[tdx].momKpi_rhophi   = Kmom2;
                            Rresults[tdx].momHw           = par().momHw;
                            Rresults[tdx].tD              = tD;
                            Rresults[tdx].tKpi            = tKpi;

                            tdx++;
                        }
                    }
                }
            }
        }
    };
    if (doKpi)
    {
        fillResultMetadata();
    }

    // D->P results ordered as (tD, tP, (momD,momP), gamma)
    for (unsigned int tDi = 0; tDi < tDs.size(); tDi++)
    {
        for (unsigned int tKpii = 0; tKpii < tKpis.size(); tKpii++)
        {
            unsigned int ddx = (tDi*tKpis.size() + tKpii)*nDtoP;
            for (auto &dP : dPList)
            {
                for (auto g : gammasDtoP)
                {
                    std::stringstream gH;
                    gH << g;

                    Dresults[ddx].gammaD = DGamma;
                    Dresults[ddx].gammaP = RhoPhiGamma;
                    Dresults[ddx].gammaH = gH.str();
                    Dresults[ddx].momD   = dP.first;
                    Dresults[ddx].momP   = dP.second;
                    Dresults[ddx].momH   = momHLabel(dP.first, dP.second);
                    Dresults[ddx].tD     = tDs[tDi];
                    Dresults[ddx].tP     = tKpis[tKpii];

                    ddx++;
                }
            }
        }
    }

    // Temporary objects
    envGetTmp(PropagatorField,           prop3dtmp);
    envGetTmp(PropagatorField,           prop3dtmpT);
    envGetTmp(ComplexField,              MColour);
    envGetTmp(std::vector<FermionField>, charmSlices);
    envGetTmp(std::vector<FermionField>, lightSlices);

    const int nDil = nDL * nDS;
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

    std::map<std::string, DistilMesonFieldMatrix<ComplexD>> rhoPhiMatCache;
    std::map<std::string, DistilMesonFieldMatrix<ComplexD>> rhoRhoDiagMatCache;
    auto rhoRhoDiagKey = [&](const std::string &key, const unsigned int t)
    {
        return key + "_t" + std::to_string(t);
    };
    auto getRhoRhoDiagMat = [&](const std::string &key, const unsigned int t) -> const DistilMesonFieldMatrix<ComplexD> &
    {
        const std::string matKey = rhoRhoDiagKey(key, t);
        auto it = rhoRhoDiagMatCache.find(matKey);
        if (it == rhoRhoDiagMatCache.end())
        {
            it = rhoRhoDiagMatCache.emplace(matKey, RhoRhoMesonMFs.at(key)(t,t,t)).first;
        }
        return it->second;
    };
    auto rhoPhiKey = [&](const std::string &kmom, const unsigned int tKpi, const unsigned int tD)
    {
        return kmom + "_tKpi" + std::to_string(tKpi) + "_tD" + std::to_string(tD);
    };
    auto getRhoPhiMat = [&](const std::string &kmom, const unsigned int tKpi,
                            const unsigned int tD) -> const DistilMesonFieldMatrix<ComplexD> &
    {
        const std::string key = rhoPhiKey(kmom, tKpi, tD);
        auto it = rhoPhiMatCache.find(key);
        if (it == rhoPhiMatCache.end())
        {
            startTimer("MesonField IO");
            std::string mfPath = par().RhoPhiStem + "rho-phi." + std::to_string(vm().getTrajectory()) + "/" + RhoPhiGamma + "_p" + kmom + ".h5";
            LOG(Message) << "reading " << mfPath << " for (tKpi,tD) = (" << tKpi << "," << tD << ")" << std::endl;
            TimerArray timer;
            std::vector<std::vector<int>> tDtKpi = {{static_cast<int>(tKpi), static_cast<int>(tD)}};
            ContractionDistilMesonField<ComplexD,ComplexF> RhoPhiMF(mfPath, nT, timer, tDtKpi);
            it = rhoPhiMatCache.emplace(key, RhoPhiMF(tKpi,tKpi,tD)).first;
            stopTimer("MesonField IO");
        }
        return it->second;
    };
    struct TimeWork
    {
        unsigned int tKpii;
        int          tHi;
    };
    auto getTHIndex = [nT](const int tD, const int tKpi, const int tH, int &tHi)
    {
        if ((tH == tD) || (tH == tKpi))
        {
            return false;
        }

        const int tDMinusTKpi = (tD - tKpi + nT) % nT;
        const int tKpiMinusTD = (tKpi - tD + nT) % nT;
        const int tHMinusTKpi = (tH - tKpi + nT) % nT;
        const int tHMinusTD   = (tH - tD + nT) % nT;
        const int tDMinusTH   = (tD - tH + nT) % nT;

        if ((tDMinusTKpi < tKpiMinusTD) && (tDMinusTH < tDMinusTKpi))
        {
            tHi = tHMinusTKpi - 1;
            return true;
        }
        if ((tKpiMinusTD <= tDMinusTKpi) && (tHMinusTD < tKpiMinusTD))
        {
            tHi = tHMinusTD - 1;
            return true;
        }
        return false;
    };

    // distinct gamma12 and gamma34 among the gamma pairs
    std::vector<Gamma::Algebra> g12s, g34s;
    std::vector<unsigned int>   g12Index, g34Index;
    auto distinctIndex = [](std::vector<Gamma::Algebra> &list, const Gamma::Algebra g)
    {
        auto it = std::find(list.begin(), list.end(), g);
        if (it == list.end())
        {
            list.push_back(g);
            return static_cast<unsigned int>(list.size() - 1);
        }
        return static_cast<unsigned int>(it - list.begin());
    };
    if (doKpi)
    {
        for (auto &gp : gammas)
        {
            g12Index.push_back(distinctIndex(g12s, gp.first));
            g34Index.push_back(distinctIndex(g34s, gp.second));
        }
    }
    // the D->P current is a gamma12 on the same D-side colour matrix
    std::vector<unsigned int> gDtoPIndex;
    for (auto g : gammasDtoP)
    {
        gDtoPIndex.push_back(distinctIndex(g12s, g));
    }
    const unsigned int nG12 = g12s.size(), nG34 = g34s.size();

    // The two colour matrices only depend on part of the labels, so they are computed once per
    // (tD,tKpi,tH) and reused for all combinations:
    //   MKpiPhi(Kmom1, g34)       = sum_{d1,d2} tr_s[ conj(phi_l[d1]) (g34 phi_l[d2]) ] RhoRho(Kmom1)(d2,d1)
    //   MDPhi(dmom, Kmom2, g12)   = sum_{d1,d2} tr_s[ conj(phi_c[d2]) (g12 phi_l[d1]) ] MFmult(dmom,Kmom2)(d1,d2)
    // The D->P three-point function is sum_x e^{i momH.x} tr_c MDPhi(dmom, momP, g).
    std::vector<std::string>                         kmom1List;
    std::vector<std::pair<std::string, std::string>> dK2List;
    if (doKpi)
    {
        for (auto &dmom : Dmoms)
        {
            for (auto &K : Kpimoms.at(dmom))
            {
                if (std::find(kmom1List.begin(), kmom1List.end(), K[0]) == kmom1List.end())
                {
                    kmom1List.push_back(K[0]);
                }
                std::pair<std::string, std::string> dK2(dmom, K[1]);
                if (std::find(dK2List.begin(), dK2List.end(), dK2) == dK2List.end())
                {
                    dK2List.push_back(dK2);
                }
            }
        }
    }
    // D->P pairs not already used by K-pi
    for (auto &dP : dPList)
    {
        if (std::find(dK2List.begin(), dK2List.end(), dP) == dK2List.end())
        {
            dK2List.push_back(dP);
        }
    }
    auto kmom1Index = [&](const std::string &k)
    {
        return static_cast<unsigned int>(std::find(kmom1List.begin(), kmom1List.end(), k) - kmom1List.begin());
    };
    auto dK2Index = [&](const std::string &d, const std::string &k)
    {
        return static_cast<unsigned int>(std::find(dK2List.begin(), dK2List.end(), std::make_pair(d, k)) - dK2List.begin());
    };
    // distinct rho-phi momenta, the (momD,momRhoPhi) pairs using each, and the D momentum of each pair
    std::vector<std::string>               k2List;
    std::vector<std::vector<unsigned int>> k2Pairs;
    std::vector<unsigned int>              dK2DIndex;
    for (unsigned int pi = 0; pi < dK2List.size(); pi++)
    {
        const auto &dK2 = dK2List[pi];
        unsigned int k2i = std::find(k2List.begin(), k2List.end(), dK2.second) - k2List.begin();
        if (k2i == k2List.size())
        {
            k2List.push_back(dK2.second);
            k2Pairs.emplace_back();
        }
        k2Pairs[k2i].push_back(pi);
        dK2DIndex.push_back(std::find(Dmoms.begin(), Dmoms.end(), dK2.first) - Dmoms.begin());
    }
    // MKpiPhi is cached for all K-pi momenta. MDPhi only holds one (momD,momRhoPhi) pair at a time:
    // every result entry needs a single pair, so all entries of a pair are finished as soon as its
    // colour matrices are computed (pairEntries below), and MDPhi does not grow with the D momenta.
    std::vector<ColourMatrixField> MKpiPhi(kmom1List.size()*nG34, ColourMatrixField(gridLD));
    std::vector<ColourMatrixField> MDPhi(nG12,                    ColourMatrixField(gridLD));
    LOG(Message) << "Caching " << MKpiPhi.size() << " K-pi colour matrices per (tD,tKpi,tH); "
                 << MDPhi.size() << " D colour matrices, reused for each of the " << dK2List.size()
                 << " (momD,momRhoPhi) pairs" << std::endl;

    // D->P current phases e^{i momH.x} on the time slice (meson-field convention), one per (momD,momP)
    std::vector<ComplexField> phaseH(dPList.size(), ComplexField(gridLD));
    std::vector<unsigned int> dPdK2Index;
    if (doDtoP)
    {
        startTimer("momentum phases");
        const Complex imag(0.0, 1.0);
        ComplexField  coor(gridLD);
        for (unsigned int pdi = 0; pdi < dPList.size(); pdi++)
        {
            std::string      hmom = momHLabel(dPList[pdi].first, dPList[pdi].second);
            std::vector<int> q    = momLabelToVec(hmom);
            phaseH[pdi] = Zero();
            for (unsigned int mu = 0; mu < q.size(); mu++)
            {
                LatticeCoordinate(coor, mu);
                phaseH[pdi] = phaseH[pdi] + (static_cast<Real>(q[mu])/env().getDim(mu))*coor;
            }
            phaseH[pdi] = exp((Real)(2*M_PI)*imag*phaseH[pdi]);
            dPdK2Index.push_back(dK2Index(dPList[pdi].first, dPList[pdi].second));
        }
        stopTimer("momentum phases");
    }

    // Result entries fed by each (momD,momRhoPhi) pair, with their offsets inside one (tD,tKpi)
    // block of the result vectors; the offsets enumerate the entries in output order, so the
    // output layout is unchanged.
    struct KpiEntry
    {
        unsigned int offset, k1i, sdx;
    };
    struct DtoPEntry
    {
        unsigned int offset, pdi, gdi;
    };
    std::vector<std::vector<KpiEntry>>  kpiPairEntries(dK2List.size());
    std::vector<std::vector<DtoPEntry>> dtopPairEntries(dK2List.size());
    if (doKpi)
    {
        unsigned int offset = 0;
        for (auto &dmom : Dmoms)
        {
            for (auto &K : Kpimoms.at(dmom))
            {
                const unsigned int k1i = kmom1Index(K[0]);
                const unsigned int pi  = dK2Index(dmom, K[1]);
                for (unsigned int sdx = 0; sdx < gammas.size(); sdx++)
                {
                    kpiPairEntries[pi].push_back({offset, k1i, sdx});
                    offset++;
                }
            }
        }
        if (offset != nMoms*gammas.size())
        {
            HADRONS_ERROR(Size, "K-pi pair entries do not cover the result block");
        }
    }
    for (unsigned int pdi = 0; pdi < dPList.size(); pdi++)
    {
        for (unsigned int gdi = 0; gdi < gammasDtoP.size(); gdi++)
        {
            dtopPairEntries[dPdK2Index[pdi]].push_back({pdi*static_cast<unsigned int>(gammasDtoP.size()) + gdi, pdi, gdi});
        }
    }

    // The D meson field only enters through the charm side:
    //   MDPhi = sum_{d1,d2} conj(phi_c[d2]) g phi_l[d1] (R D)(d1,d2) = sum_e conj(chi_c[e]) g psi_l[e],
    //   chi_c[e] = sum_d phi_c[d] conj(D(e,d)),   psi_l[e] = sum_d phi_l[d] R(d,e),
    // with R = M(rho,phi) and D = M_D. chi_c is computed once per (tD,tH,momD) and psi_l once per
    // (tKpi,tH,momRhoPhi), so a new D momentum costs one GEMM per (tD,tH) and no light-side GEMM.
    //
    // All vector sets are stored site-major, [x][e] with x = (site, spin, colour) and the dilution
    // index e fastest, i.e. as column-major (nDil x blasK) matrices A^T:
    //  - meson-field projection Psi = A M  <=>  Psi^T = M^T A^T, one GEMM;
    //  - spin-colour block on each site, P(x)[sc][s'c'] = sum_e conj(A(x)[sc][e]) Psi(x)[s'c'][e]
    //    = (A(x)^H Psi(x))[sc][s'c'], one GEMM batched over the local sites, where A(x), Psi(x)
    //    are the contiguous (nDil x 12) blocks of site x.
    // Then res[i] = sum_{s,s'} g_i[s][s'] P[s][s'] = tr_s[ g_i P^T_s ] for all gammas g_i,
    // with P^T_s transposed in spin only.
    typedef typename FermionField::scalar_type   BlasScalar;
    typedef typename FermionField::scalar_object BlasSite;
    typedef typename PropagatorField::scalar_object PropSite;
    const int     nSC        = Ns*Nc;
    const int     nSimd      = gridLD->Nsimd();
    const int64_t nOsites    = gridLD->oSites();
    const int64_t nSites     = gridLD->lSites();
    const int64_t blasK      = nSites*nSC;
    const size_t  blockSize  = static_cast<size_t>(nDil)*nDil;
    const size_t  fieldsSize = static_cast<size_t>(blasK)*nDil;
    LOG(Message) << "BLAS buffers: " << 2 + Dmoms.size() << " x " << fieldsSize*sizeof(BlasScalar)/1024./1024./1024.
                 << " GB (phi_l, psi and one chi_c per D momentum)" << std::endl;
    deviceVector<BlasScalar> blasPhiL(fieldsSize), blasPsi(fieldsSize), blasM(blockSize), blasP(nSites*nSC*nSC);
    std::vector<deviceVector<BlasScalar>> blasChi(Dmoms.size());
    for (auto &chi : blasChi)
    {
        chi.resize(fieldsSize);
    }
    BlasScalar *blasPhiLh = &blasPhiL[0], *blasPsih = &blasPsi[0], *blasMh = &blasM[0], *blasPh = &blasP[0];
    // pointer lists: n matrices starting at base, base + stride, ...
    auto makePtrs = [](deviceVector<BlasScalar *> &ptrs, BlasScalar *base, const int64_t n, const int64_t stride)
    {
        std::vector<BlasScalar *> host(n);
        for (int64_t i = 0; i < n; i++)
        {
            host[i] = base + i*stride;
        }
        ptrs.resize(n);
        acceleratorCopyToDevice((void *)host.data(), (void *)&ptrs[0], n*sizeof(BlasScalar *));
    };
    const int64_t siteStride = static_cast<int64_t>(nSC)*nDil;
    deviceVector<BlasScalar *> dPtrM, dPtrPhiL, dPtrPsi, sPtrPhiL, sPtrPsi, sPtrP;
    std::vector<deviceVector<BlasScalar *>> dPtrChi(Dmoms.size()), sPtrChi(Dmoms.size());
    makePtrs(dPtrM,    blasMh,    1, 0);
    makePtrs(dPtrPhiL, blasPhiLh, 1, 0);
    makePtrs(dPtrPsi,  blasPsih,  1, 0);
    makePtrs(sPtrPhiL, blasPhiLh, nSites, siteStride);
    makePtrs(sPtrPsi,  blasPsih,  nSites, siteStride);
    makePtrs(sPtrP,    blasPh,    nSites, nSC*nSC);
    for (unsigned int pDi = 0; pDi < Dmoms.size(); pDi++)
    {
        makePtrs(dPtrChi[pDi], &blasChi[pDi][0], 1, 0);
        makePtrs(sPtrChi[pDi], &blasChi[pDi][0], nSites, siteStride);
    }
    std::vector<BlasScalar> hostM(blockSize);
    GridBLAS BLAS;
    // Grid fields -> site-major buffer, site = osite*nSimd + lane
    auto packSiteMajor = [&](const std::vector<FermionField> &fields, BlasScalar *dst)
    {
        const int nd = nDil, ns = nSimd, nsc = nSC;
        for (int e = 0; e < nDil; e++)
        {
            autoView(f_v, fields[e], AcceleratorRead);
            accelerator_for(os, nOsites, 1, {
                for (int l = 0; l < ns; l++)
                {
                    BlasSite site = extractLane(l, f_v[os]);
                    for (int s = 0; s < Ns; s++)
                    for (int c = 0; c < Nc; c++)
                    {
                        dst[((os*ns + l)*nsc + s*Nc + c)*nd + e] = site()(s)(c);
                    }
                }
            });
        }
    };
    // per-site P (column-major 12 x 12) -> spin-transposed spin-colour matrix field
    auto unpackSpinTransposed = [&](const BlasScalar *src, PropagatorField &prop)
    {
        const int ns = nSimd, nsc = nSC;
        autoView(p_v, prop, AcceleratorWrite);
        accelerator_for(os, nOsites, 1, {
            for (int l = 0; l < ns; l++)
            {
                PropSite site;
                const BlasScalar *P = src + (os*ns + l)*nsc*nsc;
                for (int s = 0; s < Ns; s++)
                for (int sp = 0; sp < Ns; sp++)
                for (int c = 0; c < Nc; c++)
                for (int cp = 0; cp < Nc; cp++)
                {
                    site()(sp,s)(c,cp) = P[(s*Nc + c) + nsc*(sp*Nc + cp)];
                }
                insertLane(l, p_v[os], site);
            }
        });
    };
    // dst^T = Mh src^T with Mh = hostM (column-major nDil x nDil)
    auto project = [&](deviceVector<BlasScalar *> &src, deviceVector<BlasScalar *> &dst)
    {
        acceleratorCopyToDevice((void *)hostM.data(), (void *)blasMh, blockSize*sizeof(BlasScalar));
        BLAS.gemmBatched(GridBLAS_OP_N, GridBLAS_OP_N,
                         nDil, static_cast<int>(blasK), nDil,
                         BlasScalar(1.0),
                         dPtrM,
                         src,
                         BlasScalar(0.0),
                         dst);
        BLAS.synchronise();
    };
    // psi_l = phi_l M, i.e. Mh(e,r) = M(r,e)
    auto computePsi = [&](const DistilMesonFieldMatrix<ComplexD> &M)
    {
        for (int r = 0; r < nDil; r++)
        for (int e = 0; e < nDil; e++)
        {
            hostM[e + r*nDil] = BlasScalar(M(r,e).real(), M(r,e).imag());
        }
        project(dPtrPhiL, dPtrPsi);
    };
    // chi_c = phi_c D^dagger, i.e. Mh(e,d) = conj(D(e,d)); phi_c is staged in blasPsi
    auto computeChi = [&](const DistilMesonFieldMatrix<ComplexD> &D, const unsigned int pDi)
    {
        for (int d = 0; d < nDil; d++)
        for (int e = 0; e < nDil; e++)
        {
            hostM[e + d*nDil] = BlasScalar(D(e,d).real(), -D(e,d).imag());
        }
        project(dPtrPsi, dPtrChi[pDi]);
    };
    // res[i] = tr_s[ g_i P^T_s ] with P(x) = A(x)^H Psi(x)
    auto colourContract = [&](ColourMatrixField *res, deviceVector<BlasScalar *> &a,
                              const std::vector<Gamma::Algebra> &gs)
    {
        BLAS.gemmBatched(GridBLAS_OP_C, GridBLAS_OP_N,
                         nSC, nSC, nDil,
                         BlasScalar(1.0),
                         a,
                         sPtrPsi,
                         BlasScalar(0.0),
                         sPtrP);
        BLAS.synchronise();
        unpackSpinTransposed(blasPh, prop3dtmpT);
        for (unsigned int gi = 0; gi < gs.size(); gi++)
        {
            prop3dtmp = Gamma(gs[gi])*prop3dtmpT;
            res[gi]   = traceSpin(prop3dtmp);
        }
    };

    // Balanced tH assignment. Every time partition is an independent 3D sub-communicator that reads
    // its tH from the per-tH perambulator files, and the results are summed over all ranks at the
    // end, so any partition may process any tH as long as each tH is processed by exactly one.
    // The cost of a tH is its perambulator I/O: one light read per (tD,tKpi) that needs it plus one
    // charm read per tD with any light read. Weights are the measured read times (0.1 s units).
    // The assignment is greedy (most expensive tH first, to the least-loaded partition, ties to the
    // lower tH and the lower partition) and is computed identically on every rank.
    const int     nTPart     = gridHD->_processors[Tdir];
    const int     myTPart    = gridHD->_processor_coor[Tdir];
    const int64_t lightCost  = 184;
    const int64_t charmCost  = 107;
    std::vector<int64_t> tHCost(nT, 0);
    for (int t = 0; t < nT; t++)
    {
        for (auto tD : tDs)
        {
            int64_t nLight = 0;
            for (auto tKpi : tKpis)
            {
                int tHi;
                nLight += getTHIndex(static_cast<int>(tD), static_cast<int>(tKpi), t, tHi) ? 1 : 0;
            }
            tHCost[t] += (nLight > 0) ? (nLight*lightCost + charmCost) : 0;
        }
    }
    std::vector<int> tHOrder(nT);
    std::iota(tHOrder.begin(), tHOrder.end(), 0);
    std::stable_sort(tHOrder.begin(), tHOrder.end(),
                     [&](const int a, const int b) { return tHCost[a] > tHCost[b]; });
    std::vector<int64_t>          partLoad(nTPart, 0);
    std::vector<std::vector<int>> partTHs(nTPart);
    unsigned int                  idleTH = 0;
    for (auto t : tHOrder)
    {
        if (tHCost[t] == 0)
        {
            idleTH++;
            continue;
        }
        const int p = static_cast<int>(std::min_element(partLoad.begin(), partLoad.end()) - partLoad.begin());
        partLoad[p] += tHCost[t];
        partTHs[p].push_back(t);
    }
    for (int p = 0; p < nTPart; p++)
    {
        std::sort(partTHs[p].begin(), partTHs[p].end());
        std::stringstream ss;
        for (auto t : partTHs[p])
        {
            ss << " " << t;
        }
        LOG(Message) << "Time partition " << p << ": estimated perambulator I/O " << partLoad[p]/10. << " s, tH ="
                     << ss.str() << std::endl;
    }
    LOG(Message) << idleTH << " tH need no contractions and are not assigned" << std::endl;
    const std::vector<int> &myTHs = partTHs[myTPart];

    unsigned int charmReads = 0;
    unsigned int lightReads = 0;
    unsigned int skippedTH  = 0;

    startTimer("tH loop");
    for (const int tH : myTHs)
    {
        ScidacReader charmReader;
        int charmSourceOffset = -1;
        const std::string charmFilename = par().vectorStemC + "." + std::to_string(vm().getTrajectory()) + "/t" +
                                          std::to_string(tH) + "_pkg.bin";
        const std::string lightFilename = par().vectorStemL + "." + std::to_string(vm().getTrajectory()) + "/t" +
                                          std::to_string(tH) + "_pkg.bin";

        for (unsigned int tDi = 0; tDi < tDs.size(); tDi++)
        {
            unsigned int tD = tDs[tDi];

            std::vector<TimeWork> work;
            for (unsigned int tKpii = 0; tKpii < tKpis.size(); tKpii++)
            {
                int tHi;
                if (getTHIndex(static_cast<int>(tD), static_cast<int>(tKpis[tKpii]), tH, tHi))
                {
                    work.push_back({tKpii, tHi});
                }
            }

            if (work.empty())
            {
                skippedTH++;
                LOG(Message) << "No contractions require (tD,tH) = (" << tD << "," << tH
                             << "); skipping perambulator I/O" << std::endl;
                continue;
            }

            // read perambulator
            LOG(Message) << "Starting charm perambulator I/O for (tD,tH) = (" << tD << "," << tH << ")" << std::endl;
            startTimer("phi_c I/O");
            if (readRaw3DField) {
                readRawDDSlices(charmSlices, charmReader, charmFilename, charmSourceOffset, tD);
            } else {
                readConvertedDD(charmSlices, par().vectorStemC, tD, tH);
            }
            stopTimer("phi_c I/O");
            charmReads++;

            // chi_c for every D momentum, reused for all tKpi
            startTimer("computation chi_c");
            packSiteMajor(charmSlices, blasPsih);
            for (unsigned int pDi = 0; pDi < Dmoms.size(); pDi++)
            {
                computeChi(getRhoRhoDiagMat(DGamma+"_p"+Dmoms[pDi], tD), pDi);
            }
            stopTimer("computation chi_c");

            ScidacReader lightReader;
            int lightSourceOffset = -1;

            for (const auto &item : work)
            {
                const unsigned int tKpii = item.tKpii;
                const unsigned int tKpi = tKpis[tKpii];
                const int tHi = item.tHi;

                // read perambulator
                LOG(Message) << "Starting light perambulator I/O for (tKpi,tH) = (" << tKpi << "," << tH << ")" << std::endl;
                startTimer("phi_l I/O");
                if (readRaw3DField) {
                    readRawDDSlices(lightSlices, lightReader, lightFilename, lightSourceOffset, tKpi);
                } else {
                    readConvertedDD(lightSlices, par().vectorStemL, tKpi, tH);
                }
                stopTimer("phi_l I/O");
                lightReads++;

                startTimer("computation contractPhis Tree");
                packSiteMajor(lightSlices, blasPhiLh);
                //   contract 2xphi_l with Kpi(rho,rho)
                for (unsigned int k1i = 0; k1i < kmom1List.size(); k1i++)
                {
                    computePsi(getRhoRhoDiagMat(RhoRhoGamma+"_p"+kmom1List[k1i], tKpi));
                    colourContract(&MKpiPhi[k1i*nG34], sPtrPhiL, g34s);
                }
                stopTimer("computation contractPhis Tree");

                // & contract psi_l = phi_l M(rho,phi) with chi_c of every D momentum; each pair's
                // results are finished before MDPhi is overwritten by the next pair
                // (rank-local sums, merged over all ranks at the end)
                const unsigned int rdx = tDi*tKpis.size() + tKpii;
                const unsigned int tdx = rdx*nMoms*gammas.size();
                const unsigned int pdx = rdx*nDtoP;
                for (unsigned int k2i = 0; k2i < k2List.size(); k2i++)
                {
                    startTimer("computation contractPhis Tree");
                    computePsi(getRhoPhiMat(k2List[k2i], tKpi, tD));
                    stopTimer("computation contractPhis Tree");
                    for (auto pi : k2Pairs[k2i])
                    {
                        startTimer("computation contractPhis Tree");
                        colourContract(MDPhi.data(), sPtrChi[dK2DIndex[pi]], g12s);
                        stopTimer("computation contractPhis Tree");

                        startTimer("final contraction");
                        for (const auto &e : kpiPairEntries[pi])
                        {
                            const auto &MK = MKpiPhi[e.k1i*nG34 + g34Index[e.sdx]];
                            const auto &MD = MDPhi[g12Index[e.sdx]];

                            MColour = traceColour(MD)*traceColour(MK);
                            Sresults[tdx + e.offset].corr[tHi] = TensorRemove(rankSum(MColour));

                            MColour = traceColour(MD*MK);
                            Rresults[tdx + e.offset].corr[tHi] = TensorRemove(rankSum(MColour));
                        }
                        // D->P: same D-side colour matrix, colour traced and projected on momH
                        for (const auto &e : dtopPairEntries[pi])
                        {
                            MColour = phaseH[e.pdi]*traceColour(MDPhi[gDtoPIndex[e.gdi]]);
                            Dresults[pdx + e.offset].corr[tHi] = TensorRemove(rankSum(MColour));
                        }
                        stopTimer("final contraction");
                    }
                }
            }
            if (lightSourceOffset >= 0)
            {
                lightReader.close();
            }
        }
        if (charmSourceOffset >= 0)
        {
            charmReader.close();
        }
    }
    LOG(Message) << "Perambulator I/O summary on this temporal partition: charm reads = " << charmReads
                 << ", light reads = " << lightReads << ", skipped tH = " << skippedTH << std::endl;
    // each rank holds the partial sums over its own sub-volume (zero for the other timeslices)
    auto mergeResultCorr = [&](auto &results)
    {
        startTimer("result time merge");
        for (auto &result : results)
        {
            if (!result.corr.empty())
            {
                gridHD->GlobalSumVector(result.corr.data(), static_cast<int>(result.corr.size()));
            }
        }
        stopTimer("result time merge");
    };
    stopTimer("tH loop");
    LOG(Message) << "Merging results over all ranks (waits for every temporal partition to finish)" << std::endl;
    mergeResultCorr(Sresults);
    mergeResultCorr(Rresults);
    mergeResultCorr(Dresults);
    LOG(Message) << "Result merge done" << std::endl;

    // per-rank load summary, gathered to the boss so that it is logged without --debug-stdout
    {
        const std::vector<std::string> statNames = {"tH loop", "phi_l I/O", "phi_c I/O", "computation chi_c",
                                                    "computation contractPhis Tree", "final contraction",
                                                    "result time merge"};
        const int nStat  = static_cast<int>(statNames.size()) + 3;
        const int nRanks = gridHD->ProcessorCount();
        const int myRank = gridHD->ThisRank();
        std::vector<RealD> stats(static_cast<size_t>(nRanks)*nStat, 0.);
        RealD *mine = &stats[static_cast<size_t>(myRank)*nStat];
        mine[0] = myTPart;
        mine[1] = lightReads;
        mine[2] = charmReads;
        for (unsigned int i = 0; i < statNames.size(); i++)
        {
            mine[3 + i] = getDTimer(statNames[i])*1.0e-6;
        }
        gridHD->GlobalSumVector(stats.data(), static_cast<int>(stats.size()));
        LOG(Message) << "Per-rank summary (s): rank tPart lightReads charmReads tHloop phi_l(s/read) phi_c "
                     << "chi_c contractPhis final merge" << std::endl;
        for (int r = 0; r < nRanks; r++)
        {
            const RealD *s = &stats[static_cast<size_t>(r)*nStat];
            std::stringstream ss;
            ss << std::fixed << std::setprecision(1)
               << r << " " << static_cast<int>(s[0]) << " " << static_cast<int>(s[1]) << " "
               << static_cast<int>(s[2]) << " " << s[3] << " " << s[4] << "("
               << ((s[1] > 0) ? s[4]/s[1] : 0.) << ") " << s[5] << " " << s[6] << " " << s[7] << " "
               << s[8] << " " << s[9];
            LOG(Message) << "  " << ss.str() << std::endl;
        }
    }

    startTimer("results io");
    LOG(Message) << "Writing results to " << par().output << std::endl;
    if (doKpi)
    {
        saveResult(par().output+"_singlet", "DtoKpiTreeSinglet", Sresults);
        auto &Sout = envGet(HadronsSerializable, getName()+"_singlet");
        Sout = Sresults;
        saveResult(par().output+"_rearranged", "DtoKpiTreeRearranged", Rresults);
        auto &Rout = envGet(HadronsSerializable, getName()+"_rearranged");
        Rout = Rresults;
    }
    if (doDtoP)
    {
        saveResult(par().output+"_DtoP", "DtoPThreePt", Dresults);
        auto &Dout = envGet(HadronsSerializable, getName()+"_DtoP");
        Dout = Dresults;
    }
    stopTimer("results io");
}

END_MODULE_NAMESPACE

END_HADRONS_NAMESPACE

#endif // Hadrons_MDistil_DtoKpiTree_hpp_
