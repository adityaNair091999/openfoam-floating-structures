/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2019 OpenCFD Ltd.
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::RASModels::customkOmegaSST2

Description
    Implementation of the k-omega-SST turbulence model with:
    1. Buoyancy modification for two-phase flows (Devolder et al. 2017, 2018)
    2. Stress limiter for wave applications (Larsen & Fuhrman 2018)
    
    The buoyancy term suppresses turbulence at the air-water interface:
        Gb = -(νt/σt) * (∇ρ · g)
    
    The stress limiter prevents over-production of turbulence beneath waves
    by modifying the turbulent viscosity calculation:
        νt = a1*k / max(a1*ω, F2*√(2|Sij|²), a1*λ2*(p0/pΩ)*ω)
    
    where p0 = √(2|Sij|²) and pΩ = √(2|Ωij|²)

SourceFiles
    customkOmegaSST2.C

\*---------------------------------------------------------------------------*/

#ifndef customkOmegaSST2_H
#define customkOmegaSST2_H

#include "kOmegaSSTBase.H"
#include "RASModel.H"
#include "eddyViscosity.H"
#include "uniformDimensionedFields.H" 

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace RASModels
{

/*---------------------------------------------------------------------------*\
                          Class customkOmegaSST2 Declaration
\*---------------------------------------------------------------------------*/

template<class BasicTurbulenceModel>
class customkOmegaSST2
:
    public kOmegaSSTBase<eddyViscosity<RASModel<BasicTurbulenceModel>>>
{
    // Private Member Functions

        //- No copy construct
        customkOmegaSST2(const customkOmegaSST2&) = delete;

        //- No copy assignment
        void operator=(const customkOmegaSST2&) = delete;


protected:

    // Protected data
    
        //- Buoyancy modification switch
        Switch buoyancyModification_;
        
        //- Stress limiter switch (Larsen & Fuhrman 2018)
        Switch stressLimiter_;
        
        //- Turbulent Schmidt number for buoyancy term
        dimensionedScalar sigmaT_;
        
        //- Stress limiter coefficient (default 0.05)
        dimensionedScalar lambda2_;
        
        //- Gravity vector
        uniformDimensionedVectorField g_;
        

    // Protected Member Functions

        //- Calculate buoyancy production/destruction term
        virtual tmp<volScalarField> Gb() const;
        
        //- Override kSource to include buoyancy effects
        virtual tmp<fvScalarMatrix> kSource() const;

        //- Correct the turbulence viscosity with stress limiter
        virtual void correctNut(const volScalarField& S2);
        
        //- Correct the turbulence viscosity
        virtual void correctNut();


public:

    typedef typename BasicTurbulenceModel::alphaField alphaField;
    typedef typename BasicTurbulenceModel::rhoField rhoField;
    typedef typename BasicTurbulenceModel::transportModel transportModel;


    //- Runtime type information
    TypeName("customkOmegaSST2");


    // Constructors

        //- Construct from components
        customkOmegaSST2
        (
            const alphaField& alpha,
            const rhoField& rho,
            const volVectorField& U,
            const surfaceScalarField& alphaRhoPhi,
            const surfaceScalarField& phi,
            const transportModel& transport,
            const word& propertiesName = turbulenceModel::propertiesName,
            const word& type = typeName
        );


    //- Destructor
    virtual ~customkOmegaSST2() = default;
    
    
    // Member Functions
    
        //- Read model coefficients if they have changed
        virtual bool read();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace RASModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "customkOmegaSST2.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
