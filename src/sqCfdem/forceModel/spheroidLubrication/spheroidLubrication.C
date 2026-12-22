/* sqCfdem - spheroidLubrication.C  (GPLv3) */

#include "error.H"
#include "spheroidLubrication.H"
#include "addToRunTimeSelectionTable.H"
#include "quaternion.H"
#include "dataExchangeModel.H"
#include "spheroidGeometry.H"
#include "lubricationMath.H"
#include "cfdemCloudRotationSuperquadric.H"
#include <vector>

namespace Foam
{

defineTypeNameAndDebug(spheroidLubrication, 0);
addToRunTimeSelectionTable(forceModel, spheroidLubrication, dictionary);

spheroidLubrication::spheroidLubrication
(
    const dictionary& dict,
    cfdemCloud& sm
)
:
    forceModel(dict,sm),
    propsDict_(dict.subDict(typeName + "Props")),
    // No defaults: the saturation gap sets how far a collision is damped
    minGap_(readScalar(propsDict_.lookup("minGap"))),
    outerGap_(readScalar(propsDict_.lookup("outerGap"))),
    rhoParticle_(readScalar(propsDict_.lookup("rhoParticle"))),
    periodic_(dict.subDict("dividedSuperquadricProps").lookup("periodicDirections")),
    sqCloud_(nullptr),
    nCalls_(0)
{
    if (minGap_ <= 0 || outerGap_ <= minGap_ || rhoParticle_ <= 0)
    {
        FatalErrorInFunction
            << "spheroidLubricationProps: need 0 < minGap < outerGap (in units of the"
            << " volume-equivalent diameter) and rhoParticle > 0"
            << abort(FatalError);
    }
    setForceSubModels(propsDict_);
    forceSubM(0).setSwitches(1, true);      // treatForceDEM: grains only
    forceSubM(0).readSwitches();
}

spheroidLubrication::~spheroidLubrication() {}

void spheroidLubrication::setForce() const
{
    if (!sqCloud_)
    {
        sqCloud_ = dynamic_cast<cfdemCloudRotationSuperquadric*>(&particleCloud_);
        if (!sqCloud_)
            FatalErrorInFunction << "requires the superquadric cloud"
                                 << " (cfdemSolverPisoSQ)." << abort(FatalError);
    }
    const volScalarField& nufField = forceSubM(0).nuField();
    const volScalarField& rhoField = forceSubM(0).rhoField();
    const scalar dt = particleCloud_.dataExchangeM().couplingTime();
    const int N = particleCloud_.numberOfParticles();

    // Viscosity of the film: that of the fluid, taken as uniform
    const scalar mu =
        gSum((rhoField.primitiveField()*nufField.primitiveField()*nufField.mesh().V())())
       /gSum(nufField.mesh().V());

    // Every processor holds all particles, and the forces returned to LIGGGHTS are
    // summed over processors. The particles are shared out by index, not by the cell
    // that holds them: a grain momentarily outside the mesh (beyond a periodic face)
    // belongs to no cell, and the force on its neighbours would lose its reaction.
    std::vector<sqLub::Spheroid> P(N);
    std::vector<char> on(N, 0);
    scalar reach = 0, dMax = 0;
    for (int i = 0; i < N; i++)
    {
        if (sqCloud_->excluded(i)) continue;
        const vector shp = particleCloud_.shape(i);
        const vector2D blk = particleCloud_.blockiness(i);
        const std::string why =
            sqGeom::unsupportedShape(shp.x(), shp.y(), shp.z(), blk.x(), blk.y());
        if (!why.empty())
            FatalErrorInFunction << "particle " << i << ": " << why.c_str() << abort(FatalError);
        const vector x = particleCloud_.position(i);
        const quaternion q = particleCloud_.quat(i);
        vector k = sqGeom::symmetryAxis(q.w(), q.v().x(), q.v().y(), q.v().z());
        k /= mag(k) + SMALL;
        P[i].x = sqLub::V{x.x(), x.y(), x.z()};
        P[i].k = sqLub::V{k.x(), k.y(), k.z()};
        P[i].a = shp.x(); P[i].c = shp.z();
        on[i] = 1;
        reach = max(reach, shp.z());
        dMax  = max(dMax, sqGeom::dEq(shp.x(), shp.z()));
    }
    if (reach <= 0) return;
    const scalar cut = 2*reach + outerGap_*dMax;

    // linked cells over the whole domain, periodic where the mesh is
    const boundBox& box = nufField.mesh().bounds();
    const scalar lo[3] = {box.min().x(), box.min().y(), box.min().z()};
    const scalar L[3]  = {box.max().x()-lo[0], box.max().y()-lo[1], box.max().z()-lo[2]};
    const bool per[3]  = {periodic_.x() > 0.5, periodic_.y() > 0.5, periodic_.z() > 0.5};
    int nc[3];
    for (int d = 0; d < 3; d++)
    {
        nc[d] = max(1, int(L[d]/cut));
        if (per[d] && L[d] < 2*cut)
            FatalErrorInFunction << "the periodic box must be longer than " << 2*cut
                << " (twice the interaction range) in direction " << d << abort(FatalError);
    }
    auto cellOf = [&](const scalar x, const int d) -> int
    {
        scalar f = (x - lo[d])/L[d];
        if (per[d]) f -= std::floor(f);
        return min(nc[d]-1, max(0, int(f*nc[d])));
    };
    std::vector<int> head(nc[0]*nc[1]*nc[2], -1), next(N, -1);
    for (int i = 0; i < N; i++)
    {
        if (!on[i]) continue;
        const int c = cellOf(P[i].x.x,0) + nc[0]*(cellOf(P[i].x.y,1) + nc[1]*cellOf(P[i].x.z,2));
        next[i] = head[c]; head[c] = i;
    }

    label nPairs = 0, nSaturated = 0, nFailed = 0;
    scalar power = 0, qMax = 0, sumMag = 0;
    vector sumF(vector::zero);
    for (int i = 0; i < N; i++)
    {
        if (!on[i]) continue;
        if (i % Pstream::nProcs() != Pstream::myProcNo()) continue;
        const scalar di = sqGeom::dEq(P[i].a, P[i].c);
        const vector vi = particleCloud_.velocity(i), wi = sqCloud_->omegaSQ(i);
        const scalar mi = rhoParticle_*4.0/3.0*M_PI*P[i].a*P[i].a*P[i].c;
        vector F(vector::zero), T(vector::zero);

        int ci[3] = {cellOf(P[i].x.x,0), cellOf(P[i].x.y,1), cellOf(P[i].x.z,2)};
        int first[3], count[3];
        for (int d = 0; d < 3; d++)
        {
            if (nc[d] < 3) { first[d] = 0; count[d] = nc[d]; }      // visit each cell once
            else           { first[d] = ci[d]-1; count[d] = 3; }
        }
        for (int cz = 0; cz < count[2]; cz++)
        for (int cy = 0; cy < count[1]; cy++)
        for (int cx = 0; cx < count[0]; cx++)
        {
            int c[3] = {first[0]+cx, first[1]+cy, first[2]+cz};
            bool skip = false;
            for (int d = 0; d < 3; d++)
                if (c[d] < 0 || c[d] >= nc[d])
                {
                    if (!per[d]) { skip = true; break; }
                    c[d] = (c[d] + nc[d]) % nc[d];
                }
            if (skip) continue;
            for (int j = head[c[0]+nc[0]*(c[1]+nc[1]*c[2])]; j >= 0; j = next[j])
            {
                if (j == i) continue;
                sqLub::Spheroid Q = P[j];
                scalar s[3] = {Q.x.x-P[i].x.x, Q.x.y-P[i].x.y, Q.x.z-P[i].x.z};
                for (int d = 0; d < 3; d++) if (per[d]) s[d] -= L[d]*std::floor(s[d]/L[d] + 0.5);
                const sqLub::V sep{s[0], s[1], s[2]};
                const scalar r = sqLub::norm(sep);
                const scalar dij = 0.5*(di + sqGeom::dEq(Q.a, Q.c));
                const scalar hOut = outerGap_*dij;
                if (r >= P[i].c + Q.c + hOut || r < SMALL) continue;
                Q.x = P[i].x + sep;
                // the separation along ANY direction is a lower bound of the gap
                const sqLub::V u = (1.0/r)*sep;
                if (r - P[i].h(u) - Q.h(u) >= hOut) continue;

                // Order the pair by index so that both owners compute the same numbers
                const bool swap = j < i;
                const sqLub::Gap g = swap ? sqLub::gap(Q, P[i]) : sqLub::gap(P[i], Q);
                if (!g.ok || !(g.k1k2 > 0)) { nFailed++; continue; }
                if (g.g >= hOut) continue;
                const sqLub::V nn = swap ? (-1.0)*g.n : g.n;               // from i to j
                const sqLub::V ri = (swap ? g.p2 : g.p1) - P[i].x;
                const sqLub::V rj = (swap ? g.p1 : g.p2) - Q.x;
                const vector n(nn.x,nn.y,nn.z), Ri(ri.x,ri.y,ri.z), Rj(rj.x,rj.y,rj.z);
                const vector vj = particleCloud_.velocity(j), wj = sqCloud_->omegaSQ(j);
                const scalar approach = ((vi + (wi ^ Ri)) - (vj + (wj ^ Rj))) & n;

                // reduced mass of the closest points along n (translation and rotation)
                const scalar mj = rhoParticle_*4.0/3.0*M_PI*Q.a*Q.a*Q.c;
                const scalar inv =
                    (1 + 5*magSqr(Ri ^ n)/(sqr(P[i].a) + sqr(P[i].c)))/mi
                  + (1 + 5*magSqr(Rj ^ n)/(sqr(Q.a) + sqr(Q.c)))/mj;
                const scalar C = mu*sqLub::squeezeCoeff(g), hMin = minGap_*dij;
                const scalar fn = sqLub::filmForce(g.g, approach, C, 1.0/inv, hMin, hOut, dt);
                const vector f = -fn*n;
                F += f;
                T += Ri ^ f;
                nPairs++;
                if (g.g < minGap_*dij) nSaturated++;
                power += 0.5*fn*approach;
                qMax = max(qMax, fn*inv*dt/(mag(approach) + VSMALL));
            }
        }
        sumF += F;  sumMag += mag(F);
        forceSubM(0).partToArray(i, F, vector::zero);
        sqCloud_->addHydroTorque(i, T);
    }

    // the two forces of every pair must cancel, also across processors
    reduce(sumF, sumOp<vector>());  reduce(sumMag, sumOp<scalar>());
    if (mag(sumF) > 1e-6*(sumMag + VSMALL))
    {
        WarningInFunction << "pair forces do not cancel: net " << sumF
            << ", sum of magnitudes " << sumMag << endl;
    }

    nCalls_++;
    if (nCalls_ <= 3 || nCalls_ % 1000 == 0)
    {
        reduce(nPairs, sumOp<label>());  reduce(nSaturated, sumOp<label>());
        reduce(nFailed, sumOp<label>()); reduce(power, sumOp<scalar>());
        reduce(qMax, maxOp<scalar>());
        Info<< type() << ": call " << nCalls_ << ": " << nPairs/2 << " pairs in range, "
            << nSaturated/2 << " below minGap, " << nFailed << " not converged; dissipation "
            << power << "; largest fraction of an approach speed removed in one interval "
            << qMax << endl;
    }
}

} // namespace Foam
