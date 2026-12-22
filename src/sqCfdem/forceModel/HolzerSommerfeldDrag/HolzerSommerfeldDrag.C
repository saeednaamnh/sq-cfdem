/* sqCfdem - HolzerSommerfeldDrag.C  (GPLv3)
   Orientation-dependent drag for prolate spheroids.
   Uses base-class virtuals shape()/quat() (implemented by
   cfdemCloudRotationSuperquadric). The fluid velocity and the voidage are taken
   at the particle ('fluidInterpolation cellPoint;') or in its cell ('cell').
   The reaction on the fluid is accumulated here, cell by cell, so that it is
   the exact opposite of the drag on the particles. */

#include "error.H"
#include "HolzerSommerfeldDrag.H"
#include "addToRunTimeSelectionTable.H"
#include "quaternion.H"
#include "spheroidGeometry.H"
#include "cfdemCloudRotationSuperquadric.H"
#include "fluidAtParticle.H"

namespace Foam
{

defineTypeNameAndDebug(HolzerSommerfeldDrag, 0);
addToRunTimeSelectionTable(forceModel, HolzerSommerfeldDrag, dictionary);

HolzerSommerfeldDrag::HolzerSommerfeldDrag
(
    const dictionary& dict,
    cfdemCloud& sm
)
:
    forceModel(dict,sm),
    propsDict_(dict.subDict(typeName + "Props")),
    velFieldName_(propsDict_.lookupOrDefault<word>("velFieldName","U")),
    U_(sm.mesh().lookupObject<volVectorField>(velFieldName_)),
    voidfractionFieldName_
    (
        propsDict_.lookupOrDefault<word>("voidfractionFieldName","voidfraction")
    ),
    voidfraction_
    (
        sm.mesh().lookupObject<volScalarField>(voidfractionFieldName_)
    ),
    // No default: whether the drag is corrected for the local solid fraction
    // changes the physics of every dense case, so the user must state it.
    useDiFeliceCorrection_(propsDict_.lookup("voidageCorrection")),
    interpolate_(readFluidInterpolation(propsDict_, typeName)),
    exchangeK_
    (
        IOobject("sqExchangeK", sm.mesh().time().timeName(), sm.mesh(),
                 IOobject::NO_READ, IOobject::NO_WRITE),
        sm.mesh(),
        dimensionedScalar("0", dimensionSet(1,-3,-1,0,0), 0)
    ),
    exchangeS_
    (
        IOobject("sqExchangeS", sm.mesh().time().timeName(), sm.mesh(),
                 IOobject::NO_READ, IOobject::NO_WRITE),
        sm.mesh(),
        dimensionedVector("0", dimensionSet(1,-2,-2,0,0), vector::zero)
    )
{
    setForceSubModels(propsDict_);
    forceSubM(0).readSwitches();
    particleCloud_.checkCG(true);
}

HolzerSommerfeldDrag::~HolzerSommerfeldDrag() {}

void HolzerSommerfeldDrag::setForce() const
{
    const volScalarField& nufField = forceSubM(0).nuField();
    const volScalarField& rhoField = forceSubM(0).rhoField();

    const cfdemCloudRotationSuperquadric* sq =
        dynamic_cast<const cfdemCloudRotationSuperquadric*>(&particleCloud_);
    if (!sq)
        FatalError << "HolzerSommerfeldDrag requires the superquadric cloud"
                   << " (cfdemSolverPisoSQ)." << abort(FatalError);

    const boundBox& box = U_.mesh().bounds();
    const fluidAtParticle<vector> UAt(U_, box, interpolate_);
    const fluidAtParticle<scalar> epsAt(voidfraction_, box, interpolate_);
    const scalarField& cellV = U_.mesh().V();
    scalarField& K = exchangeK_.primitiveFieldRef();
    vectorField& S = exchangeS_.primitiveFieldRef();
    K = 0;
    S = vector::zero;
    vector sumDrag(vector::zero);

    for (int index = 0; index < particleCloud_.numberOfParticles(); index++)
    {
        if (sq->excluded(index)) continue;      // not coupled (e.g. wall spheres): no drag
        const label cellI =
            static_cast<label>(particleCloud_.cfdemCloud::cellIDs()[index][0]);
        if (cellI < 0) continue;

        const vector pos = particleCloud_.position(index);
        const vector Ufluid = UAt(pos, cellI);
        const vector Us = particleCloud_.velocity(index);
        const vector Ur = Ufluid - Us;
        const scalar magUr = mag(Ur);
        if (magUr < SMALL) continue;

        const vector shp = particleCloud_.shape(index);
        const vector2D blk = particleCloud_.blockiness(index);
        const std::string why =
            sqGeom::unsupportedShape(shp.x(), shp.y(), shp.z(), blk.x(), blk.y());
        if (!why.empty())
        {
            FatalError << "HolzerSommerfeldDrag: particle " << index << ": "
                       << why.c_str() << abort(FatalError);
        }
        const scalar a = shp.x();
        const scalar c = shp.z();

        const quaternion q = particleCloud_.quat(index);
        vector k = sqGeom::symmetryAxis(q.w(), q.v().x(), q.v().y(), q.v().z());
        k /= mag(k) + SMALL;

        const scalar cosA = mag(k & (Ur/magUr));

        // Hoelzer & Sommerfeld C_D referred to the volume-equivalent sphere,
        // optionally with the Di Felice voidage correction in its standard
        // (superficial-velocity) form; see sqGeom::dragCoefficient.
        scalar Re = 0;
        const scalar dragCoeff = sqGeom::dragCoefficient
        (
            rhoField[cellI], nufField[cellI], a, c, cosA, magUr,
            min(scalar(1), max(scalar(0.1), epsAt(pos, cellI))), useDiFeliceCorrection_, Re
        );                                                   // F = coeff*Ur
        const vector drag = dragCoeff*Ur;

        forceSubM(0).partToArray(index, drag, vector::zero, Ufluid, dragCoeff);

        // opposite force on the fluid, in the cells that hold the particle's volume
        const int nC = static_cast<int>(particleCloud_.cellsPerParticle()[index][0]);
        for (int s = 0; s < nC; s++)
        {
            const label cellS =
                static_cast<label>(particleCloud_.cfdemCloud::cellIDs()[index][s]);
            const scalar w = particleCloud_.particleWeights()[index][s];
            if (cellS < 0 || w <= 0) continue;
            sqGeom::addExchange
                (dragCoeff, Us, Ufluid, U_[cellS], w, cellV[cellS], K[cellS], S[cellS]);
        }
        sumDrag += drag;
    }

    // Action = reaction, checked at every call: the force on the fluid at the
    // current velocity must be minus the total drag on the particles.
    vector sumFluid(vector::zero);
    scalar scale = 0;
    forAll(K, cI)
    {
        sumFluid += (S[cI] - K[cI]*U_[cI])*cellV[cI];
        scale    += (mag(S[cI]) + K[cI]*mag(U_[cI]))*cellV[cI];
    }
    reduce(sumDrag, sumOp<vector>());
    reduce(sumFluid, sumOp<vector>());
    reduce(scale, sumOp<scalar>());
    if (mag(sumFluid + sumDrag) > 1e-8*(scale + VSMALL))
    {
        WarningInFunction
            << "momentum exchange not balanced: drag on particles " << sumDrag
            << ", force on fluid " << sumFluid << endl;
    }
}

} // namespace Foam
