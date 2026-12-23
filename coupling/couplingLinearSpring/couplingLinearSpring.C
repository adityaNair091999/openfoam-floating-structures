/*---------------------------------------------------------------------------*\
  couplingLinearSpring — two-body symmetric spring restraint
  GNU GPL v3+
\*---------------------------------------------------------------------------*/

#include "couplingLinearSpring.H"
#include "addToRunTimeSelectionTable.H"
#include "rigidBodyModel.H"
#include "Time.H"
#include "spatialTransform.H"

namespace Foam
{
namespace RBD
{
namespace restraints
{

defineTypeNameAndDebug(couplingLinearSpring, 0);
addToRunTimeSelectionTable(restraint, couplingLinearSpring, dictionary);

// ── constructor ─────────────────────────────────────────────────────────────

couplingLinearSpring::couplingLinearSpring
(
    const word& name,
    const dictionary& dict,
    const rigidBodyModel& model
)
:
    restraint(name, dict, model),
    bodyAName_(""),
    bodyBName_(""),
    refAttachA_(Zero),
    refAttachB_(Zero),
    stiffness_(0.0),
    damping_(0.0),
    restLength_(0.0),
    alpha_(1.0),
    deadband_(0.0),
    maxForce_(GREAT),
    maxDampingForce_(GREAT),
    coordSystem_("local"),
    dampingAtPoint_(false),
    directionLocked_(false)
{
    read(dict);
}

autoPtr<restraint> couplingLinearSpring::clone() const
{
    return autoPtr<restraint>(new couplingLinearSpring(*this));
}

// ── read / write ─────────────────────────────────────────────────────────────

bool couplingLinearSpring::read(const dictionary& dict)
{
    restraint::read(dict);

    coeffs_.readEntry("bodyA",      bodyAName_);
    coeffs_.readEntry("bodyB",      bodyBName_);
    coeffs_.readEntry("refAttachA", refAttachA_);
    coeffs_.readEntry("refAttachB", refAttachB_);
    coeffs_.readEntry("stiffness",  stiffness_);
    coeffs_.readEntry("damping",    damping_);
    coeffs_.readEntry("restLength", restLength_);

    alpha_           = coeffs_.getOrDefault<scalar>("alpha",           1.0);
    deadband_        = coeffs_.getOrDefault<scalar>("deadband",        0.0);
    maxForce_        = coeffs_.getOrDefault<scalar>("maxForce",        GREAT);
    maxDampingForce_ = coeffs_.getOrDefault<scalar>("maxDampingForce", GREAT);
    coordSystem_     = coeffs_.getOrDefault<word>  ("coordSystem",     "local");
    dampingAtPoint_  = coeffs_.getOrDefault<bool>  ("dampingAtPoint",  false);
    directionLocked_ = coeffs_.getOrDefault<bool>  ("directionLocked", false);

    idA_ = model_.bodyID(bodyAName_);
    idB_ = model_.bodyID(bodyBName_);
    idsResolved_ = true;

    if (idA_ < 0)
        FatalErrorInFunction
            << "Body '" << bodyAName_ << "' not found in restraint '"
            << name_ << "'" << exit(FatalError);

    if (idB_ < 0)
        FatalErrorInFunction
            << "Body '" << bodyBName_ << "' not found in restraint '"
            << name_ << "'" << exit(FatalError);

    if (idA_ == idB_)
        FatalErrorInFunction
            << "Restraint '" << name_ << "': bodyA and bodyB are the same ('"
            << bodyAName_ << "')" << exit(FatalError);

    haveInitLocal_ = false;
    havePrevR_     = false;
    haveInitDir_   = false;
    initUnitVec_   = Zero;

    return true;
}

void couplingLinearSpring::write(Ostream& os) const
{
    restraint::write(os);

    os.writeEntry("bodyA",           bodyAName_);
    os.writeEntry("bodyB",           bodyBName_);
    os.writeEntry("refAttachA",      refAttachA_);
    os.writeEntry("refAttachB",      refAttachB_);
    os.writeEntry("stiffness",       stiffness_);
    os.writeEntry("damping",         damping_);
    os.writeEntry("restLength",      restLength_);
    os.writeEntry("alpha",           alpha_);
    os.writeEntry("deadband",        deadband_);
    os.writeEntry("maxForce",        maxForce_);
    os.writeEntry("maxDampingForce", maxDampingForce_);
    os.writeEntry("coordSystem",     coordSystem_);
    os.writeEntry("dampingAtPoint",  dampingAtPoint_);
    os.writeEntry("directionLocked", directionLocked_);
}

// ── helper ───────────────────────────────────────────────────────────────────

point couplingLinearSpring::worldPoint
(
    const label bodyId,
    const vector& pLocal
) const
{
    const spatialTransform X = model_.X0(bodyId);
    return X.r() + (X.E() & pLocal);
}

// ── core physics ─────────────────────────────────────────────────────────────

void couplingLinearSpring::restrain
(
    scalarField&,
    Field<spatialVector>& fx,
    const rigidBodyModelState&
) const
{
    const Time& obr = model_.time();

    if (!idsResolved_)
    {
        idA_ = model_.bodyID(bodyAName_);
        idB_ = model_.bodyID(bodyBName_);
        idsResolved_ = true;
        if (idA_ < 0 || idB_ < 0 || idA_ == idB_) return;
    }

    // Convert globalInit coords to local frame once
    if (coordSystem_ == "globalInit" && !haveInitLocal_)
    {
        const spatialTransform XA = model_.X0(idA_);
        const spatialTransform XB = model_.X0(idB_);
        refA_local_ = XA.E().T() & (refAttachA_ - XA.r());
        refB_local_ = XB.E().T() & (refAttachB_ - XB.r());
        haveInitLocal_ = true;
    }

    const vector& pA = (coordSystem_ == "globalInit") ? refA_local_ : refAttachA_;
    const vector& pB = (coordSystem_ == "globalInit") ? refB_local_ : refAttachB_;

    // Attachment point positions in world frame
    const point xA = worldPoint(idA_, pA);
    const point xB = worldPoint(idB_, pB);

    // Displacement vector with semi-implicit blending
    const vector rNow = xA - xB;
    vector r = (alpha_ < 1.0 && havePrevR_)
             ? alpha_*rNow + (1.0 - alpha_)*prevR_
             : rNow;

    prevR_     = rNow;
    havePrevR_ = true;

    const scalar L = mag(r);
    if (L < VSMALL)
    {
        Info<< "couplingLinearSpring '" << name_
            << "': near-zero spring length at t="
            << obr.value() << " - skipping." << nl;
        return;
    }

    // ── Extension and direction ──────────────────────────────────────────────

    if (directionLocked_ && !haveInitDir_)
    {
        initUnitVec_ = r / L;
        haveInitDir_ = true;
        Info<< "couplingLinearSpring '" << name_
            << "': direction locked to e0=" << initUnitVec_
            << " at t=" << obr.value() << nl;
    }

    vector e;
    scalar ext;

    if (directionLocked_)
    {
        // Locked: responds only to separation along initial direction
        e   = initUnitVec_;
        ext = (r & initUnitVec_) - restLength_;
    }
    else
    {
        // Standard: full 3D
        e   = r / L;
        ext = L - restLength_;
    }

    if (deadband_ > 0 && mag(ext) < deadband_) ext = 0.0;

    // ── Full 3D extension (diagnostic only) ──────────────────────────────────
    const scalar ext3D = L - restLength_;

    // ── Spring force ─────────────────────────────────────────────────────────

    const scalar Fs = stiffness_ * ext;

    // ── Damping velocity ─────────────────────────────────────────────────────

    vector vA_damping, vB_damping;

    if (dampingAtPoint_)
    {
        vA_damping = model_.v(idA_, pA).l();
        vB_damping = model_.v(idB_, pB).l();
    }
    else
    {
        vA_damping = model_.v(idA_, Zero).l();
        vB_damping = model_.v(idB_, Zero).l();
    }

    const vector vRel   = vA_damping - vB_damping;
    const scalar vAlong = vRel & e;

    // Damping force — capped to prevent timestep collapse at wave arrival
    scalar Fd = damping_ * vAlong;
    if (mag(Fd) > maxDampingForce_)
    {
        Fd = sign(Fd) * maxDampingForce_;
    }

    // ── Total force and moments ──────────────────────────────────────────────

    vector F = -(Fs + Fd) * e;

    // Optional total force clamp
    if (maxForce_ < GREAT)
    {
        const scalar fmag = mag(F);
        if (fmag > maxForce_) F *= (maxForce_ / fmag);
    }

    // Moments about world origin (Featherstone convention)
    const vector MA = xA ^ F;
    const vector MB = xB ^ (-F);

    // Apply equal and opposite forces and moments to both bodies
    fx[idA_] += spatialVector(MA,  F);
    fx[idB_] += spatialVector(MB, -F);

    // ── Diagnostic output ────────────────────────────────────────────────────

    const spatialTransform XA = model_.X0(idA_);
    const spatialTransform XB = model_.X0(idB_);
    const point COR_A = XA.r();
    const point COR_B = XB.r();

    Info<< "\n=== couplingLinearSpring: " << name_ << " ===" << nl
        << " t=" << obr.value() << " s" << nl
        << " mode=" << (directionLocked_ ? "direction-locked" : "standard (full 3D)") << nl
        << " dampingMode=" << (dampingAtPoint_ ? "at attachment point" : "at CoR") << nl
        << "--- Geometry ---" << nl
        << " A(" << bodyAName_ << ")  COR=" << COR_A << "  xA=" << xA << nl
        << " B(" << bodyBName_ << ")  COR=" << COR_B << "  xB=" << xB << nl
        << " r(t)=" << r << "  |r(t)|=" << L << nl
        << " e=" << e
        << (directionLocked_ ? "  [locked to initial]" : "  [current deformed]") << nl
        << " L0=" << restLength_ << "  ext=" << ext << " m" << nl
        << " ext3D (full 3D, diagnostic only)=" << ext3D << " m" << nl
        << "--- Forces ---" << nl
        << " Fs (spring)=" << Fs << " N" << nl
        << " Fd (damping)=" << Fd << " N" << nl
        << " F_total=" << (Fs + Fd) << " N" << nl
        << " F on A: " << F << "  |F|=" << mag(F) << " N" << nl
        << "--- Damping ---" << nl
        << " vA=(" << vA_damping << ")  vB=(" << vB_damping << ")" << nl
        << " vRel=(" << vRel << ")  vAlong=" << vAlong << " m/s" << nl
        << "===" << endl;
}

} // namespace restraints
} // namespace RBD
} // namespace Foam
