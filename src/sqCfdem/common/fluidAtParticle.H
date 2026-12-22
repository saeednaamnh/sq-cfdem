/*---------------------------------------------------------------------------*\
    sqCfdem - superquadric extension for CFDEMcoupling-PUBLIC   (GPLv3)

    fluidAtParticle.H
    The value of a fluid field at a particle centre.

    'fluidInterpolation cellPoint;'  linear between cell centres, cell points
                                     and boundary faces; exact for a linear
                                     velocity field on a uniform mesh
    'fluidInterpolation cell;'       the value of the cell, the same for every
                                     particle in it. In a sheared bed this is a
                                     staircase: once the drag is strong (low
                                     Stokes number) particles move as rigid
                                     blocks, one per layer of cells, and shear
                                     only at the cell faces.

    The entry has no default because it changes the result of every flow that
    is not uniform.
\*---------------------------------------------------------------------------*/

#ifndef fluidAtParticle_H
#define fluidAtParticle_H

#include "fvCFD.H"
#include "interpolationCellPoint.H"

namespace Foam
{

//- Read the mandatory entry; true for cellPoint, false for cell
inline bool readFluidInterpolation(const dictionary& props, const word& model)
{
    if (!props.found("fluidInterpolation"))
    {
        FatalErrorInFunction
            << model << "Props: state 'fluidInterpolation cellPoint;' (fluid"
            << " velocity interpolated to each particle) or 'fluidInterpolation"
            << " cell;' (one value per cell: only for uniform flow)."
            << abort(FatalError);
    }
    const word w(props.lookup("fluidInterpolation"));
    if (w != "cellPoint" && w != "cell")
    {
        FatalErrorInFunction
            << model << "Props: fluidInterpolation must be cellPoint or cell,"
            << " found " << w << abort(FatalError);
    }
    return w == "cellPoint";
}


template<class Type>
class fluidAtParticle
{
    typedef GeometricField<Type, fvPatchField, volMesh> fieldType;

    const fieldType& psi_;
    const boundBox& box_;       // bounds of the whole domain
    autoPtr<interpolationCellPoint<Type>> interp_;

public:

    fluidAtParticle(const fieldType& psi, const boundBox& box, const bool interpolate)
    :
        psi_(psi),
        box_(box),
        interp_()
    {
        if (interpolate) interp_.reset(new interpolationCellPoint<Type>(psi));
    }

    //- Value at position p of a particle whose centre lies in cell cellI
    Type operator()(const vector& p, const label cellI) const
    {
        if (!interp_.valid()) return psi_[cellI];

        // DEM positions leave the periodic box by up to a neighbour skin
        // between reneighbourings: evaluate on the boundary, not beyond it
        const vector q(max(box_.min(), min(box_.max(), p)));
        return interp_().interpolate(q, cellI);
    }
};

} // namespace Foam

#endif
