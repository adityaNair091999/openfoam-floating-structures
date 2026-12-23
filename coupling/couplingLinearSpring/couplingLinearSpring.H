/*---------------------------------------------------------------------------*\
    couplingLinearSpring: two-body symmetric spring restraint

    Features:
    - coordSystem = "local" or "globalInit"
    - directionLocked: extension computed only along initial unit vector
    - dampingAtPoint: velocity at attachment point or CoR
    - maxDampingForce: cap on damping force to prevent timestep collapse
    - Comprehensive diagnostic output

    GNU GPL v3+
\*---------------------------------------------------------------------------*/

#ifndef RBD_restraints_couplingLinearSpring_H
#define RBD_restraints_couplingLinearSpring_H

#include "rigidBodyRestraint.H"

namespace Foam
{
namespace RBD
{
namespace restraints
{

class couplingLinearSpring : public restraint
{
    // --- user-configurable ---

    word    bodyAName_;
    word    bodyBName_;

    vector  refAttachA_;
    vector  refAttachB_;

    scalar  stiffness_;
    scalar  damping_;
    scalar  restLength_;
    scalar  alpha_;
    scalar  deadband_;
    scalar  maxForce_;
    scalar  maxDampingForce_;   // cap on |Fd| to prevent timestep collapse

    word    coordSystem_;
    bool    dampingAtPoint_;
    bool    directionLocked_;

    // --- cached state (mutable for const restrain) ---

    mutable label   idA_           = -1;
    mutable label   idB_           = -1;
    mutable bool    idsResolved_   = false;

    mutable vector  prevR_         = Zero;
    mutable bool    havePrevR_     = false;

    mutable bool    haveInitLocal_ = false;
    mutable vector  refA_local_    = Zero;
    mutable vector  refB_local_    = Zero;

    mutable bool    haveInitDir_   = false;
    mutable vector  initUnitVec_   = Zero;

    point worldPoint(const label bodyId, const vector& pLocal) const;

public:

    TypeName("couplingLinearSpring");

    couplingLinearSpring
    (
        const word& name,
        const dictionary& dict,
        const rigidBodyModel& model
    );

    virtual ~couplingLinearSpring() {}

    virtual autoPtr<restraint> clone() const;

    virtual bool read(const dictionary& dict);
    virtual void write(Ostream& os) const;

    virtual void restrain
    (
        scalarField& tau,
        Field<spatialVector>& fx,
        const rigidBodyModelState& state
    ) const;
};

} // namespace restraints
} // namespace RBD
} // namespace Foam

#endif
