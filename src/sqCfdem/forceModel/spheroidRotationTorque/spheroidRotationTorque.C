/* sqCfdem - spheroidRotationTorque.C  (GPLv3) */

#include "error.H"
#include "spheroidRotationTorque.H"
#include "addToRunTimeSelectionTable.H"
#include "quaternion.H"
#include "fvCFD.H"
#include "spheroidGeometry.H"
#include "cfdemCloudRotationSuperquadric.H"
#include "fluidAtParticle.H"
#include "lubricationMath.H"

namespace Foam
{

defineTypeNameAndDebug(spheroidRotationTorque, 0);
addToRunTimeSelectionTable(forceModel, spheroidRotationTorque, dictionary);

spheroidRotationTorque::spheroidRotationTorque
(
    const dictionary& dict,
    cfdemCloud& sm
)
:
    forceModel(dict,sm),
    propsDict_(dict.subDict(typeName + "Props")),
    velFieldName_(propsDict_.lookupOrDefault<word>("velFieldName","U")),
    U_(sm.mesh().lookupObject<volVectorField>(velFieldName_)),
    interpolate_(readFluidInterpolation(propsDict_, typeName)),
    voidfraction_
    (
        sm.mesh().lookupObject<volScalarField>
            (propsDict_.lookupOrDefault<word>("voidfractionFieldName","voidfraction"))
    ),
    crowding_(false),
    sqCloud_(nullptr)   // cast deferred: cloud not fully constructed yet
{
    // No default: in a dense bed the choice changes every torque several-fold
    const word w(propsDict_.lookup("crowding"));
    if (w == "Brinkman") crowding_ = true;
    else if (w != "none")
        FatalErrorInFunction << typeName << "Props: crowding must be Brinkman or none, found "
                             << w << abort(FatalError);
    setForceSubModels(propsDict_);
    forceSubM(0).readSwitches();
}

spheroidRotationTorque::~spheroidRotationTorque() {}

void spheroidRotationTorque::setForce() const
{
    if (!sqCloud_)
    {
        sqCloud_ = dynamic_cast<cfdemCloudRotationSuperquadric*>(&particleCloud_);
        if (!sqCloud_)
            FatalError << "spheroidRotationTorque requires the superquadric "
                       << "cloud (cfdemSolverPisoSQ)." << abort(FatalError);
    }
    const volScalarField& nufField = forceSubM(0).nuField();
    const volScalarField& rhoField = forceSubM(0).rhoField();

    // velocity-gradient fields once per call
    const volTensorField gradU(fvc::grad(U_));
    const fluidAtParticle<tensor> gradAt(gradU, U_.mesh().bounds(), interpolate_);

    const fluidAtParticle<scalar> epsAt(voidfraction_, U_.mesh().bounds(), interpolate_);

    for (int index = 0; index < particleCloud_.numberOfParticles(); index++)
    {
        if (sqCloud_->excluded(index)) continue;    // e.g. wall spheres: no torque
        const label cellI =
            static_cast<label>(particleCloud_.cfdemCloud::cellIDs()[index][0]);
        if (cellI < 0) continue;

        const vector shp = particleCloud_.shape(index);
        const vector2D blk = particleCloud_.blockiness(index);
        const std::string why =
            sqGeom::unsupportedShape(shp.x(), shp.y(), shp.z(), blk.x(), blk.y());
        if (!why.empty())
        {
            FatalError << "spheroidRotationTorque: particle " << index << ": "
                       << why.c_str() << abort(FatalError);
        }
        const scalar a = shp.x(), c = shp.z();

        const quaternion q = particleCloud_.quat(index);
        vector k = sqGeom::symmetryAxis(q.w(), q.v().x(), q.v().y(), q.v().z());
        k /= mag(k) + SMALL;

        // OpenFOAM's gradient is d_i U_j: curl U = 2 (*skew(grad U))
        const tensor G  = gradAt(particleCloud_.position(index), cellI);
        const vector Wf = *skew(G);
        const vector wp = sqCloud_->omegaSQ(index);
        const vector dW = Wf - wp;

        const symmTensor E = symm(G);
        const vector Ek = E & k;

        scalar XC, YC, YH;
        sqGeom::rotResist(a, c, XC, YC, YH);

        const scalar mu = rhoField[cellI]*nufField[cellI];
        // Kim & Karrila (1991) normalise the prolate resistance functions
        // X^C, Y^C, Y^H (rotResist) by the SEMI-MAJOR axis: T = 8 pi mu c^3 (...).
        // The near-spherical fallback in rotResist (c <= a: X^C = Y^C = 1)
        // uses the volume-equivalent radius, R^3 = a^2 c. (Using a^2 c for
        // prolate particles made every torque too small by a factor c^2/a^2.)
        const scalar R3 = (c > a) ? c*c*c : a*a*c;
        // Crowding: the bed screens the flow around a rotating particle over the
        // distance sqrt(k), which raises its torque. The permeability k is the one
        // implied by the Stokes limit of the drag closure (Hoelzer-Sommerfeld with
        // Di Felice), so translation and rotation see the same bed. The factor is that
        // of the volume-equivalent sphere, applied to spin and strain alike: the
        // Bretherton parameter, and with it a free particle's Jeffery orbit, is unchanged.
        scalar crowd = 1.0;
        if (crowding_)
        {
            const scalar eps =
                min(scalar(1), max(scalar(0.3), epsAt(particleCloud_.position(index), cellI)));
            if (eps < 1 - 1e-9)
            {
                const scalar d = sqGeom::dEq(a, c), nu = nufField[cellI];
                scalar Re = 0;
                const scalar beta = sqGeom::dragCoefficient
                    (rhoField[cellI], nu, a, c, std::sqrt(1.0/3.0), 1e-6*nu/d, eps, true, Re);
                const scalar n = (1 - eps)/(4.0/3.0*M_PI*a*a*c);
                crowd = sqLub::brinkmanRotation
                    (0.5*d/std::sqrt(sqLub::permeability(mu, eps, n, beta)));
            }
        }
        const scalar pref = 8.0*M_PI*mu*R3*crowd;

        const vector dWpar  = (k & dW)*k;
        const vector dWperp = dW - dWpar;

        const vector T = pref*( XC*dWpar + YC*dWperp + YH*(k ^ Ek) );

        sqCloud_->addHydroTorque(index, T);
    }
}

} // namespace Foam
