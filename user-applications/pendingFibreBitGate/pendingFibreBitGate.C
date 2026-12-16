/*---------------------------------------------------------------------------*\
Application
    pendingFibreBitGate

Description
    Gate (b0) of research/designs/2026-12-15-S49-planar-pending-fibre.md
    section 9 (red team 16 C5; verification 20 defect D4): on a tilted state,
    set C_B.xz equal to TWICE C_B.xx going in -- the value, the source column
    and the boundaryCoeffs column; a factor 2 is exact in binary -- and xz out
    must equal 2 xx out TO THE LAST BIT in every cell. Repeated with
    C_B.yz := 2 C_B.yy. FAIL: one cell. With xz := xx a header that reads the
    TWIN's source or boundaryCoeffs column passed; with 2 xx it gets half the
    data. internalCoeffs is the operator, equal in both columns: only the text
    pin of scripts/check_s49_source.py sees a twin-column read of it.

    It runs the solver's pending-fibre predictor on a written state and
    nothing else: the same matrix (Euler ddt plus the Gauss upwind convection
    of thetaPendingB on the written skeleton flux), the same row scaling
    dt/V, the tensor solve, then skippedComponentSolve::solve -- the SHIPPED
    header the solver calls (../phaseClotAxisymmetricFluid), with
    thetaPendingB's own fvSolution entry. xx (yy) is solved by OpenFOAM's own
    component loop and xz (yz) by the header, from the same data times 2, so
    one differing bit is a difference between the two paths.

    Why this is a cluster test: both paths end in lduMatrix::solver
    (libOpenFOAM) through fvMatrix (libfiniteVolume). The Mac has the headers
    only (scripts/typecheck_solver.sh: front end, nothing links).

    A gate must be able to fail: -mutate raises the source of the skipped
    component by one ulp in every cell whose twin's source is not zero, after
    it was set to twice its twin's, and the gate must then exit 1. Every cell,
    because the rounding of the solve can absorb one ulp of one cell (header
    shim of verification 20, docket report 21: one cell left 0 of 40 cells
    different, every cell 33 and 27 of 40); the source, because a Gauss-Seidel
    sweep overwrites a cell's start value without reading it.
    A state that is not tilted, or whose twin component is zero everywhere
    after the solve, is refused: it would pass as 0 == 0.

Usage
    In a returned child's case directory, with controlDict's startFrom on the
    tilted state (it holds thetaPendingB and phiSkelOwn):

        pendingFibreBitGate [-flux phiSkelOwn] [-mutate]

    Exit 0: in both pairs skipped == 2 x twin bitwise. Exit 1: a cell differs.

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "Time.H"
#include "fvMesh.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "fvMatrices.H"
#include "fvmDdt.H"
#include "gaussConvectionScheme.H"
#include "upwind.H"
#include "PstreamReduceOps.H"
#include <cmath>
#include <cstring>
#include <limits>

#include "skippedComponentSolve.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addOption
    (
        "flux", "name", "the face flux that carries thetaPendingB"
    );
    argList::addBoolOption
    (
        "mutate", "negative control: one ulp on the source; must exit 1"
    );

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const word fluxName(args.optionLookupOrDefault<word>("flux", "phiSkelOwn"));
    const bool mutate = args.optionFound("mutate");

    const surfaceScalarField phi
    (
        IOobject
        (
            fluxName, runTime.name(), mesh,
            IOobject::MUST_READ, IOobject::NO_WRITE
        ),
        mesh
    );

    const pTraits<symmTensor>::labelType solved
    (
        mesh.validComponents<symmTensor>()
    );
    // (skipped component, its solved twin)
    const direction pairs[2][2] =
    {
        {symmTensor::XZ, symmTensor::XX},
        {symmTensor::YZ, symmTensor::YY}
    };

    label nDifferAll = 0;
    for (label k = 0; k < 2; ++k)
    {
        const direction s = pairs[k][0];
        const direction d = pairs[k][1];
        if (solved[s] != -1 || solved[d] == -1)
        {
            FatalErrorInFunction
                << "the gate needs a mesh on which "
                << pTraits<symmTensor>::componentNames[s] << " is skipped and "
                << pTraits<symmTensor>::componentNames[d] << " is solved "
                << "(z empty); validComponents<symmTensor> is " << solved
                << exit(FatalError);
        }

        volSymmTensorField C
        (
            IOobject
            (
                "thetaPendingB", runTime.name(), mesh,
                IOobject::MUST_READ, IOobject::NO_WRITE
            ),
            mesh
        );
        label nTilted = 0;
        forAll(C, celli)
        {
            if (C[celli][s] != 0) { ++nTilted; }
        }
        reduce(nTilted, sumOp<label>());
        if (nTilted == 0)
        {
            FatalErrorInFunction
                << "thetaPendingB at time " << runTime.name() << " holds no "
                << "cell with " << pTraits<symmTensor>::componentNames[s]
                << " != 0: not a tilted state (design section 9 (b0))."
                << exit(FatalError);
        }

        // the skipped component := 2 x its twin, going in (cells and patches)
        {
            const volScalarField twin(scalar(2)*C.component(d));
            C.replace(s, twin);
        }
        // the old-time level fvm::ddt reads is the value going in
        C.oldTime();

        fvSymmTensorMatrix eqn
        (
            fvm::ddt(C)
          + fv::gaussConvectionScheme<symmTensor>
            (
                mesh,
                phi,
                tmp<surfaceInterpolationScheme<symmTensor>>
                (
                    new upwind<symmTensor>(mesh, phi)
                )
            ).fvmDiv(phi, C)
        );
        // every row times dt/V: the solver's scaleToFieldUnits, restated
        {
            const scalar dt = runTime.deltaTValue();
            const scalarField& V = mesh.V();
            const scalarField sc(dt/V);
            const labelUList& l = eqn.lduAddr().lowerAddr();
            const labelUList& u = eqn.lduAddr().upperAddr();
            scalarField& lo = eqn.lower();
            scalarField& up = eqn.upper();
            forAll(up, f)
            {
                up[f] *= sc[l[f]];
                lo[f] *= sc[u[f]];
            }
            eqn.diag() *= sc;
            eqn.source() *= sc;
            forAll(eqn.internalCoeffs(), patchi)
            {
                const labelUList& fc = eqn.lduAddr().patchAddr(patchi);
                Field<symmTensor>& ic = eqn.internalCoeffs()[patchi];
                Field<symmTensor>& bc = eqn.boundaryCoeffs()[patchi];
                forAll(fc, i)
                {
                    ic[i] *= sc[fc[i]];
                    bc[i] *= sc[fc[i]];
                }
            }
        }
        // D4: the skipped column := 2 x its twin's on the source and on the
        // boundary coefficients as well, set outright (a patch's own
        // reference value is not reached by C.replace)
        {
            Field<symmTensor>& src = eqn.source();
            forAll(src, celli)
            {
                src[celli][s] = 2*src[celli][d];
            }
            forAll(eqn.boundaryCoeffs(), patchi)
            {
                Field<symmTensor>& bc = eqn.boundaryCoeffs()[patchi];
                forAll(bc, i)
                {
                    bc[i][s] = 2*bc[i][d];
                }
            }
            if (mutate)
            {
                forAll(src, celli)
                {
                    if (src[celli][d] != 0)
                    {
                        src[celli][s] = std::nextafter
                        (
                            src[celli][s],
                            std::numeric_limits<scalar>::infinity()
                        );
                    }
                }
            }
        }
        eqn.solve();
        C.correctBoundaryConditions();
        const label nSkipped = skippedComponentSolve::solve
        (
            eqn, C, mesh.solution().solverDict(C.name())
        );

        const symmTensorField& Ci = C.primitiveField();
        label nDiffer = 0, nNonZero = 0;
        forAll(Ci, celli)
        {
            const scalar a = Ci[celli][s];
            const scalar b = 2*Ci[celli][d];
            if (std::memcmp(&a, &b, sizeof(scalar)) != 0) { ++nDiffer; }
            if (b != 0) { ++nNonZero; }
        }
        reduce(nDiffer, sumOp<label>());
        reduce(nNonZero, sumOp<label>());
        Info<< "PENDING_FIBRE_BIT_GATE pair="
            << pTraits<symmTensor>::componentNames[s] << ":"
            << pTraits<symmTensor>::componentNames[d]
            << " time=" << runTime.name()
            << " cells=" << returnReduce(Ci.size(), sumOp<label>())
            << " tiltedCellsIn=" << nTilted
            << " skippedSolved=" << nSkipped
            << " twinNonZeroOut=" << nNonZero
            << " differ=" << nDiffer
            << " mutate=" << (mutate ? "yes" : "no") << endl;
        if (nNonZero == 0)
        {
            FatalErrorInFunction
                << pTraits<symmTensor>::componentNames[d] << " is zero in "
                << "every cell after the solve: the comparison would pass as "
                << "0 == 2 x 0." << exit(FatalError);
        }
        nDifferAll += nDiffer;
    }

    Info<< "PENDING_FIBRE_BIT_GATE " << (nDifferAll == 0 ? "PASS" : "FAIL")
        << endl;
    return nDifferAll == 0 ? 0 : 1;
}


// ************************************************************************* //
