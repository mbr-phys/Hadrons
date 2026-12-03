/*
 * MixedPrecisionRBPrecFGMRES.hpp, part of Hadrons (https://github.com/aportelli/Hadrons)
 *
 * Copyright (C) 2015 - 2026
 *
 * Author: Matthew Black <matthewkblack@protonmail.com>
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
#ifndef Hadrons_MSolver_MixedPrecisionRBPrecFGMRES_hpp_
#define Hadrons_MSolver_MixedPrecisionRBPrecFGMRES_hpp_

#include <Hadrons/Global.hpp>
#include <Hadrons/Module.hpp>
#include <Hadrons/ModuleFactory.hpp>
#include <Hadrons/Solver.hpp>

BEGIN_HADRONS_NAMESPACE

/******************************************************************************
 *       Mixed-precision Schur red-black preconditioned flexible GMRES        *
 ******************************************************************************/
BEGIN_MODULE_NAMESPACE(MSolver)

class MixedPrecisionRBPrecFGMRESPar: Serializable
{
public:
    GRID_SERIALIZABLE_CLASS_MEMBERS(MixedPrecisionRBPrecFGMRESPar,
                                    std::string , innerAction,
                                    std::string , outerAction,
                                    unsigned int, maxInnerIteration,
                                    unsigned int, maxOuterIteration,
                                    unsigned int, restartLength,
                                    std::string , innerSolver,
                                    unsigned int, innerRestartLength,
                                    double      , innerResidual,
                                    double      , residual,
                                    std::string , outerGuesser);
};

template <typename FImplInner, typename FImplOuter>
class TMixedPrecisionRBPrecFGMRES:
    public Module<MixedPrecisionRBPrecFGMRESPar>
{
public:
    FERM_TYPE_ALIASES(FImplInner, Inner);
    FERM_TYPE_ALIASES(FImplOuter, Outer);
    SOLVER_TYPE_ALIASES(FImplOuter,);
    typedef FNonHermitianSchurOpInner SchurFMatInner;
private:
    // Restarted GMRES(m) for the single-precision inner solve.
    //
    // With an identity preconditioner, Grid's FlexibleGeneralisedMinimalResidual
    // is plain GMRES(m), but it allocates and zeroes 2(m+1)+2 lattice fields at
    // every restart (and is rebuilt for every preconditioner application). On
    // GPUs that allocation dominated the inner solve. This class performs the
    // same arithmetic (modified Gram-Schmidt Arnoldi, Givens QR, same stopping
    // rule) but keeps its Krylov basis allocated for the lifetime of the
    // module, and does not store the redundant preconditioned basis z = v.
    class InnerGMRES
    {
    public:
        InnerGMRES(const double tolerance,
                   const unsigned int maxIteration,
                   const unsigned int restartLength)
        : tolerance_(tolerance)
        , maxIteration_(maxIteration)
        , restartLength_(restartLength)
        , H_(Eigen::MatrixXcd::Zero(restartLength, restartLength + 1))
        , y_(restartLength + 1, 0.)
        , gamma_(restartLength + 1, 0.)
        , c_(restartLength + 1, 0.)
        , s_(restartLength + 1, 0.)
        {}

        // Solves op psi = src from psi = 0; returns the number of iterations.
        unsigned int operator()(LinearOperatorBase<FermionFieldInner> &op,
                                const FermionFieldInner &src,
                                FermionFieldInner &psi)
        {
            allocate(src.Grid());
            psi.Checkerboard() = src.Checkerboard();
            converged_ = false;

            const RealD ssq = norm2(src);
            if (ssq == 0.)
            {
                psi       = Zero();
                converged_ = true;
                return 0;
            }

            const RealD  rsq        = tolerance_*tolerance_*ssq;
            unsigned int iterations = 0;
            RealD        cp         = 0.;

            while (iterations < maxIteration_)
            {
                cp = cycle(op, src, psi, rsq, iterations);
                if (cp <= rsq)
                {
                    converged_ = true;
                    break;
                }
            }

            return iterations;
        }

        bool converged(void) const
        {
            return converged_;
        }

        double matrixTime(void) const
        {
            return matrixTimer_.useconds()*1.0e-6;
        }

        double linalgTime(void) const
        {
            return linalgTimer_.useconds()*1.0e-6;
        }

        void resetTimers(void)
        {
            matrixTimer_.Reset();
            linalgTimer_.Reset();
        }
    private:
        void allocate(GridBase *grid)
        {
            if ((grid != grid_) || (v_.size() != restartLength_ + 1))
            {
                v_.clear();
                v_.reserve(restartLength_ + 1);
                for (unsigned int i = 0; i < restartLength_ + 1; ++i)
                {
                    v_.emplace_back(grid);
                }
                w_    = std::make_unique<FermionFieldInner>(grid);
                r_    = std::make_unique<FermionFieldInner>(grid);
                grid_ = grid;
            }
        }

        // One GMRES(m) cycle; returns the estimated squared residual.
        RealD cycle(LinearOperatorBase<FermionFieldInner> &op,
                    const FermionFieldInner &src, FermionFieldInner &psi,
                    const RealD rsq, unsigned int &iterations)
        {
            auto  &v  = v_;
            auto  &w  = *w_;
            auto  &r  = *r_;
            RealD cp = 0.;

            w.Checkerboard() = src.Checkerboard();
            r.Checkerboard() = src.Checkerboard();
            for (auto &vi: v)
            {
                vi.Checkerboard() = src.Checkerboard();
            }

            matrixTimer_.Start();
            op.Op(psi, w);
            matrixTimer_.Stop();

            linalgTimer_.Start();
            r         = src - w;
            gamma_[0] = sqrt(norm2(r));
            if (gamma_[0].real() == 0.)
            {
                linalgTimer_.Stop();
                return 0.;
            }
            v[0] = ComplexD(1./gamma_[0])*r;
            linalgTimer_.Stop();

            for (unsigned int i = 0; i < restartLength_; ++i)
            {
                ++iterations;

                // Arnoldi step, modified Gram-Schmidt
                matrixTimer_.Start();
                op.Op(v[i], w);
                matrixTimer_.Stop();

                linalgTimer_.Start();
                for (unsigned int j = 0; j <= i; ++j)
                {
                    H_(i, j) = innerProduct(v[j], w);
                    w        = w - ComplexD(H_(i, j))*v[j];
                }
                H_(i, i + 1) = sqrt(norm2(w));
                // A zero norm is a lucky breakdown: the solution is exact in
                // the current subspace and v[i+1] is never used. Record it
                // now: qrUpdate() below always sets H_(i, i + 1) to zero.
                const bool breakdown = (std::abs(H_(i, i + 1)) == 0.);
                if (!breakdown)
                {
                    v[i + 1] = ComplexD(1./H_(i, i + 1))*w;
                }
                linalgTimer_.Stop();

                qrUpdate(i);
                cp = norm(gamma_[i + 1]); // as in Grid FGMRES (std or thrust complex)

                if ((i == restartLength_ - 1) || (iterations >= maxIteration_)
                    || (cp <= rsq) || breakdown)
                {
                    computeSolution(psi, i);

                    return cp;
                }
            }

            return cp;
        }

        void qrUpdate(const unsigned int iter)
        {
            for (unsigned int i = 0; i < iter; ++i)
            {
                auto tmp       = -s_[i]*ComplexD(H_(iter, i)) + c_[i]*ComplexD(H_(iter, i + 1));
                H_(iter, i)     = conjugate(c_[i])*ComplexD(H_(iter, i)) + conjugate(s_[i])*ComplexD(H_(iter, i + 1));
                H_(iter, i + 1) = tmp;
            }

            auto nu  = sqrt(std::norm(H_(iter, iter)) + std::norm(H_(iter, iter + 1)));
            c_[iter] = H_(iter, iter)/nu;
            s_[iter] = H_(iter, iter + 1)/nu;

            H_(iter, iter)     = nu;
            H_(iter, iter + 1) = 0.;

            gamma_[iter + 1] = -s_[iter]*gamma_[iter];
            gamma_[iter]     = conjugate(c_[iter])*gamma_[iter];
        }

        void computeSolution(FermionFieldInner &psi, const unsigned int iter)
        {
            linalgTimer_.Start();
            for (int i = iter; i >= 0; --i)
            {
                y_[i] = gamma_[i];
                for (unsigned int k = i + 1; k <= iter; ++k)
                {
                    y_[i] = y_[i] - ComplexD(H_(k, i))*y_[k];
                }
                y_[i] = y_[i]/ComplexD(H_(i, i));
            }
            for (unsigned int i = 0; i <= iter; ++i)
            {
                psi = psi + v_[i]*y_[i];
            }
            linalgTimer_.Stop();
        }
    private:
        double                                    tolerance_;
        unsigned int                              maxIteration_;
        unsigned int                              restartLength_;
        Eigen::MatrixXcd                          H_;
        std::vector<ComplexD>                     y_, gamma_, c_, s_;
        GridBase                                  *grid_{nullptr};
        std::vector<FermionFieldInner>            v_;
        std::unique_ptr<FermionFieldInner>        w_, r_;
        bool                                      converged_{false};
        GridStopWatch                             matrixTimer_, linalgTimer_;
    };

    class SchurKrylovPreconditioner:
        public LinearFunction<FermionFieldInner>
    {
    public:
        using LinearFunction<FermionFieldInner>::operator();

        SchurKrylovPreconditioner(SchurFMatInner &op,
                                  const std::string &solver,
                                  const double residual,
                                  const unsigned int maxIteration,
                                  const unsigned int restartLength,
                                  InnerGMRES &gmres)
        : op_(op)
        , solver_(solver)
        , residual_(residual)
        , maxIteration_(maxIteration)
        , restartLength_(restartLength)
        , gmres_(gmres)
        {}

        virtual void operator()(const FermionFieldInner &source,
                                FermionFieldInner &solution)
        {
            solution = Zero();
            unsigned int iterations = 0;
            if (solver_ == "BiCGSTAB")
            {
                BiCGSTAB<FermionFieldInner> solver(residual_, maxIteration_, false);
                solver(op_, source, solution);
                iterations = std::min<unsigned int>(static_cast<unsigned int>(solver.IterationsToComplete), maxIteration_);
            }
            else if (solver_ == "FGMRES")
            {
                // identity-preconditioned FGMRES == GMRES(m), persistent workspace
                iterations = gmres_(op_, source, solution);
                if (!gmres_.converged())
                {
                    ++unconvergedCount_;
                }
            }
            else
            {
                HADRONS_ERROR(Argument, "unknown mixed-precision FGMRES inner solver '" + solver_ + "'");
            }

            ++applicationCount_;
            iterationCount_ += iterations;

            const double solutionNorm2 = norm2(solution);
            if (!std::isfinite(solutionNorm2))
            {
                HADRONS_ERROR(Runtime, "single-precision Schur " + solver_ + " preconditioner produced a non-finite correction");
            }
        }

        std::uint64_t getApplicationCount(void) const
        {
            return applicationCount_;
        }

        std::uint64_t getIterationCount(void) const
        {
            return iterationCount_;
        }

        std::uint64_t getUnconvergedCount(void) const
        {
            return unconvergedCount_;
        }
    private:
        SchurFMatInner &op_;
        std::string     solver_;
        double          residual_;
        unsigned int    maxIteration_;
        unsigned int    restartLength_;
        InnerGMRES      &gmres_;
        std::uint64_t   applicationCount_{0};
        std::uint64_t   iterationCount_{0};
        std::uint64_t   unconvergedCount_{0};
    };
public:
    TMixedPrecisionRBPrecFGMRES(const std::string name);
    virtual ~TMixedPrecisionRBPrecFGMRES(void) = default;
    virtual std::vector<std::string> getInput(void);
    virtual std::vector<std::string> getOutput(void);
    virtual DependencyMap getObjectDependencies(void);
protected:
    virtual void setup(void);
    virtual void execute(void);
};

MODULE_REGISTER_TMP(MixedPrecisionRBPrecFGMRES, ARG(TMixedPrecisionRBPrecFGMRES<FIMPLF, FIMPLD>), MSolver);
MODULE_REGISTER_TMP(ZMixedPrecisionRBPrecFGMRES, ARG(TMixedPrecisionRBPrecFGMRES<ZFIMPLF, ZFIMPLD>), MSolver);

/******************************************************************************
 *              TMixedPrecisionRBPrecFGMRES implementation                    *
 ******************************************************************************/
template <typename FImplInner, typename FImplOuter>
TMixedPrecisionRBPrecFGMRES<FImplInner, FImplOuter>
::TMixedPrecisionRBPrecFGMRES(const std::string name)
: Module<MixedPrecisionRBPrecFGMRESPar>(name)
{}

template <typename FImplInner, typename FImplOuter>
std::vector<std::string>
TMixedPrecisionRBPrecFGMRES<FImplInner, FImplOuter>::getInput(void)
{
    std::vector<std::string> in = {par().innerAction, par().outerAction};

    if (!par().outerGuesser.empty())
    {
        in.push_back(par().outerGuesser);
    }

    return in;
}

template <typename FImplInner, typename FImplOuter>
std::vector<std::string>
TMixedPrecisionRBPrecFGMRES<FImplInner, FImplOuter>::getOutput(void)
{
    return {getName(), getName() + "_subtract"};
}

template <typename FImplInner, typename FImplOuter>
DependencyMap
TMixedPrecisionRBPrecFGMRES<FImplInner, FImplOuter>
::getObjectDependencies(void)
{
    DependencyMap dep;

    dep.insert({par().innerAction, getName()});
    dep.insert({par().innerAction, getName() + "_subtract"});
    dep.insert({par().outerAction, getName()});
    dep.insert({par().outerAction, getName() + "_subtract"});
    if (!par().outerGuesser.empty())
    {
        dep.insert({par().outerGuesser, getName()});
        dep.insert({par().outerGuesser, getName() + "_subtract"});
    }

    return dep;
}

#define SOLVER_BODY                                                                          \
ZeroGuesser<FermionFieldOuter> defaultGuesser;                                               \
LinearFunction<FermionFieldOuter> &guesser =                                                 \
    (guesserPt == nullptr) ? defaultGuesser : *guesserPt;                                    \
SchurFMatInner innerSchur(imat);                                                             \
innerGmres->resetTimers();                                                                   \
SchurKrylovPreconditioner innerPreconditioner(                                               \
    innerSchur, par().innerSolver, par().innerResidual,                                      \
    par().maxInnerIteration, par().innerRestartLength, *innerGmres);                         \
MixedPrecisionFlexibleGeneralisedMinimalResidual<                                            \
    FermionFieldOuter, FermionFieldInner> fgmres(                                            \
        par().residual, par().maxOuterIteration, innerGrid,                                  \
        innerPreconditioner, par().restartLength);                                           \
HADRONS_DEFAULT_NON_HERMITIAN_SCHUR_SOLVE<FermionFieldOuter> schurSolver(fgmres);            \
schurSolver.subtractGuess(subGuess);                                                         \
schurSolver(omat, source, sol, guesser);                                                     \
LOG(Message) << "Mixed-precision FGMRES (" << par().innerSolver                              \
             << " inner) completed with " << fgmres.IterationCount                           \
             << " outer iterations and "                                                     \
             << innerPreconditioner.getIterationCount()                                      \
             << " accumulated inner iterations in "                                          \
             << innerPreconditioner.getApplicationCount()                                    \
             << " preconditioner applications" << std::endl;                                 \
if (par().innerSolver == "FGMRES")                                                           \
{                                                                                            \
    LOG(Message) << "Inner GMRES: " << innerPreconditioner.getUnconvergedCount()             \
                 << " unconverged applications, matrix "                                     \
                 << innerGmres->matrixTime() << " s, linalg "                                \
                 << innerGmres->linalgTime() << " s" << std::endl;                           \
}

template <typename FImplInner, typename FImplOuter>
void TMixedPrecisionRBPrecFGMRES<FImplInner, FImplOuter>::setup(void)
{
    if (par().maxInnerIteration == 0)
    {
        HADRONS_ERROR(Argument, "zero maximum inner iteration");
    }
    if (par().maxOuterIteration == 0)
    {
        HADRONS_ERROR(Argument, "zero maximum outer iteration");
    }
    if (par().restartLength == 0)
    {
        HADRONS_ERROR(Argument, "zero FGMRES restart length");
    }
    if (par().restartLength > par().maxOuterIteration)
    {
        HADRONS_ERROR(Argument, "FGMRES restart length exceeds maximum outer iteration");
    }
    if ((par().innerSolver != "BiCGSTAB") &&
        (par().innerSolver != "FGMRES"))
    {
        HADRONS_ERROR(Argument, "inner solver must be 'BiCGSTAB' or 'FGMRES'");
    }
    if ((par().innerSolver == "FGMRES") &&
        ((par().innerRestartLength == 0) ||
         (par().innerRestartLength > par().maxInnerIteration)))
    {
        HADRONS_ERROR(Argument, "invalid inner FGMRES restart length");
    }
    if (!std::isfinite(par().innerResidual) || (par().innerResidual < 0.0))
    {
        HADRONS_ERROR(Argument, "inner residual must be finite and non-negative");
    }
    if (!std::isfinite(par().residual) || (par().residual <= 0.0))
    {
        HADRONS_ERROR(Argument, "outer residual must be finite and positive");
    }

    const auto innerLs = env().getObjectLs(par().innerAction);
    const auto outerLs = env().getObjectLs(par().outerAction);
    if (innerLs != outerLs)
    {
        HADRONS_ERROR(Size, "inner and outer actions have different fifth dimensions");
    }

    auto &imat = envGet(FMatInner, par().innerAction);
    auto &omat = envGet(FMatOuter, par().outerAction);
    auto *innerGrid = getGrid<FermionFieldInner>(true, innerLs);
    auto *outerGrid = getGrid<FermionFieldOuter>(true, outerLs);
    const auto &innerDimensions = innerGrid->GlobalDimensions();
    const auto &outerDimensions = outerGrid->GlobalDimensions();
    bool dimensionsMatch = (innerDimensions.size() == outerDimensions.size());

    for (int d = 0; dimensionsMatch &&
         (d < static_cast<int>(innerDimensions.size())); ++d)
    {
        dimensionsMatch = (innerDimensions[d] == outerDimensions[d]);
    }

    if (!dimensionsMatch)
    {
        HADRONS_ERROR(Size, "inner and outer actions have different global dimensions");
    }

    const std::string innerPolicy = (par().innerResidual == 0.0) ? "fixed-work inner mode" : "inner residual " + std::to_string(par().innerResidual);

    LOG(Message) << "Setting up mixed-precision non-Hermitian Schur FGMRES for "
                 << "inner/outer action '" << par().innerAction << "'/'"
                 << par().outerAction << "', outer residual " << par().residual
                 << ", maximum outer iteration " << par().maxOuterIteration
                 << ", restart length " << par().restartLength
                 << ", inner solver " << par().innerSolver
                 << ", maximum inner iteration " << par().maxInnerIteration
                 << ((par().innerSolver == "FGMRES") ? ", inner restart length " + std::to_string(par().innerRestartLength) : std::string())
                 << ", " << innerPolicy << std::endl;

    LinearFunction<FermionFieldOuter> *guesserPt = nullptr;
    if (!par().outerGuesser.empty())
    {
        guesserPt = &envGet(LinearFunction<FermionFieldOuter>, par().outerGuesser);
    }

    // Workspace of the inner GMRES, shared by both solvers below and kept for
    // the module lifetime so the Krylov basis is allocated only once.
    auto innerGmres = std::make_shared<InnerGMRES>(par().innerResidual,
                                                   par().maxInnerIteration,
                                                   par().innerRestartLength);

    auto makeSolver = [&imat, &omat, innerGrid, guesserPt, innerGmres, this](bool subGuess)
    {
        return [&imat, &omat, innerGrid, guesserPt, innerGmres, subGuess, this]
        (FermionFieldOuter &sol, const FermionFieldOuter &source)
        {
            SOLVER_BODY;
        };
    };

    auto solver = makeSolver(false);
    envCreate(Solver, getName(), outerLs, solver, omat);
    auto solverSubtract = makeSolver(true);
    envCreate(Solver, getName() + "_subtract", outerLs, solverSubtract, omat);
}

#undef SOLVER_BODY

template <typename FImplInner, typename FImplOuter>
void TMixedPrecisionRBPrecFGMRES<FImplInner, FImplOuter>::execute(void)
{}

END_MODULE_NAMESPACE
END_HADRONS_NAMESPACE

#endif // Hadrons_MSolver_MixedPrecisionRBPrecFGMRES_hpp_
