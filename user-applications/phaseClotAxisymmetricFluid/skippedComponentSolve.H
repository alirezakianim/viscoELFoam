/*---------------------------------------------------------------------------*\
  S49 F-A (research/designs/2026-12-15-S49-planar-pending-fibre.md section 5;
  docket 20261214-1228-q-oi157-stability, red team 16 C5).

  OpenFOAM-13's fvMatrix<Type>::solveSegregated does not solve a component in
  a direction the mesh does not solve (fvMatrixSolve.C: "validComponents[cmpt]
  == -1 -> continue"; on a mesh with z empty: xz and yz of a symmetric
  tensor). A transported symmetric tensor then keeps those components at the
  cell's old value while the others are carried.

  solve() solves each skipped component from the coefficients the tensor
  matrix ALREADY holds (lower, upper, diag, the component of the source and of
  the boundary coefficients: copied, nothing is assembled again), through
  fvMatrix<scalar>::solveSegregated with the controls it is given, and writes
  the result into psi. The components the tensor solve handles are not read
  and not written. Without a coupled patch (the solver runs serial) the
  scalar path is the tensor path's arithmetic operation for operation, so a
  skipped component fed the data of a solved one returns that one's bits:
  gate (b0), user-applications/pendingFibreBitGate.

  SHARED by the solver (solveContentComponents) and that gate.
\*---------------------------------------------------------------------------*/

#ifndef skippedComponentSolve_H
#define skippedComponentSolve_H

#include "fvMatrices.H"
#include "volFields.H"

namespace Foam
{
namespace skippedComponentSolve
{

//- Solve the components of psi that eqn.solve() skipped; returns how many.
inline label solve
(
    fvSymmTensorMatrix& eqn,
    volSymmTensorField& psi,
    const dictionary& controls
)
{
    const fvMesh& mesh = psi.mesh();
    const pTraits<symmTensor>::labelType solved
    (
        mesh.validComponents<symmTensor>()
    );
    // const: lduMatrix's non-const lower() and upper() allocate
    const fvSymmTensorMatrix& ceqn = eqn;
    label nSkipped = 0;
    for (direction c = 0; c < symmTensor::nComponents; ++c)
    {
        if (solved[c] != -1)
        {
            continue;
        }
        ++nSkipped;
        // named as solveSegregated would name the component's solve
        volScalarField psiC
        (
            IOobject
            (
                psi.name() + pTraits<symmTensor>::componentNames[c],
                mesh.time().name(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            psi.component(c)
        );
        fvScalarMatrix skippedEqn(psiC, ceqn.dimensions());
        skippedEqn.lower() = ceqn.lower();
        skippedEqn.upper() = ceqn.upper();
        skippedEqn.diag() = ceqn.diag();
        skippedEqn.source() = ceqn.source().component(c);
        forAll(skippedEqn.internalCoeffs(), patchi)
        {
            skippedEqn.internalCoeffs()[patchi] =
                eqn.internalCoeffs()[patchi].component(c);
            skippedEqn.boundaryCoeffs()[patchi] =
                eqn.boundaryCoeffs()[patchi].component(c);
        }
        skippedEqn.solve(controls);
        psi.primitiveFieldRef().replace(c, psiC.primitiveField());
    }
    if (nSkipped > 0)
    {
        psi.correctBoundaryConditions();
    }
    return nSkipped;
}

} // End namespace skippedComponentSolve
} // End namespace Foam

#endif
