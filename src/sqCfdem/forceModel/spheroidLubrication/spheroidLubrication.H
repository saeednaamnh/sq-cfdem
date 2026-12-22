/* sqCfdem - spheroidLubrication.H  (GPLv3)
   Squeeze lubrication between pairs of prolate spheroids: the leading 1/h term for
   the approach of the closest points, with the exact gap and film curvatures
   (common/lubricationMath.H). Acts on the grains only: the two forces of a pair
   are opposite, so the fluid receives no net momentum. */
#ifndef spheroidLubricationModel_H
#define spheroidLubricationModel_H

#include "forceModel.H"

namespace Foam
{

class cfdemCloudRotationSuperquadric;

class spheroidLubrication
:
    public forceModel
{
    dictionary propsDict_;
    scalar     minGap_;         // saturation gap / d_eq
    scalar     outerGap_;       // range / d_eq
    scalar     rhoParticle_;
    vector     periodic_;
    mutable cfdemCloudRotationSuperquadric* sqCloud_;
    mutable label nCalls_;

public:
    TypeName("spheroidLubrication");

    spheroidLubrication(const dictionary& dict, cfdemCloud& sm);
    ~spheroidLubrication();

    void setForce() const;
};

} // namespace Foam
#endif
