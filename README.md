# OpenFOAM extensions for floating structures in waves

Two pieces of C++ I wrote on top of OpenFOAM (openfoam.com releases) while modelling floating structures under wave loading.

## k-omega SST for wave simulations (`turbulence/customkOmegaSST2`)

Standard two-equation models tend to produce far too much turbulence at the air-water interface and beneath non-breaking waves. This model starts from OpenFOAM's `kOmegaSSTBase` and adds two published corrections:

- **Buoyancy term** in the k equation, `Gb = -(nut/sigmaT) (grad(rho) . g)`, which damps turbulence at the interface (Devolder et al., 2017 and 2018).
- **Stress limiter** on the eddy viscosity, which limits over-production in nearly potential flow (Larsen and Fuhrman, 2018).

Each can be switched on or off (`buoyancyModification`, `stressLimiter`). Both are on by default. The buoyancy term needs a `rho` field, as created by `interFoam`.

To use it, register the model in your incompressible turbulence library and add the class folder to the include path in `Make/options`:

```cpp
#include "customkOmegaSST2.H"
makeRASModel(customkOmegaSST2);
```

## Two-body spring coupling (`coupling/couplingLinearSpring`)

A rigid-body restraint that connects two bodies in `rigidBodyDynamics` with a linear spring and damper between chosen attachment points. Each body gets an equal and opposite force, with the matching moment.

| Entry | Meaning |
|---|---|
| `bodyA`, `bodyB` | The two bodies to connect |
| `refAttachA`, `refAttachB` | Attachment points |
| `stiffness`, `damping`, `restLength` | Spring properties |
| `coordSystem` | `local` (default) or `globalInit` |
| `directionLocked` | Act only along the initial direction |
| `dampingAtPoint` | Take damping velocity at the attachment point |
| `deadband` | Ignore extensions smaller than this |
| `maxForce`, `maxDampingForce` | Force caps |
| `alpha` | Blends the current and previous separation |

The spring acts in both tension and compression. It does not go slack like a rope.

Build it as part of a user restraint library linked against `rigidBodyDynamics`, then load that library in your case.

## Publications

The two-body spring coupling is the connector used in the following papers. The turbulence model was not used in them. If you use the coupling, please cite:

1. Nair, A., Mi, C., Verdin, P. G. and Huang, L. (2026). High-fidelity simulation of a novel rope-mesh structure for a floating photovoltaic array in waves. *Marine Structures*, 109, 104089. https://doi.org/10.1016/j.marstruc.2026.104089
2. Nair, A., Verdin, P. G. and Huang, L. Array scaling effects on hydrodynamic loading, connector force distribution and mooring response in rope-mesh floating photovoltaic system. *Marine Structures*, 112, 104249. https://doi.org/10.1016/j.marstruc.2026.104249

## Status

This repository holds source only. It has not been compiled from this copy, and it has no test case.

## Licence

GNU GPL v3 or later, as for OpenFOAM. The turbulence model keeps the OpenFOAM Foundation and OpenCFD copyright notices. This project is not approved or endorsed by OpenCFD Ltd, owner of the OPENFOAM trade mark.
