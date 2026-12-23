/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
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

\*---------------------------------------------------------------------------*/

#include "customkOmegaSST2.H"
#include "fvOptions.H"
#include "bound.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace RASModels
{

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

template<class BasicTurbulenceModel>
tmp<volScalarField> customkOmegaSST2<BasicTurbulenceModel>::Gb() const
{
    // Create zero field as default
    tmp<volScalarField> tGb = tmp<volScalarField>::New
    (
        IOobject
        (
            "Gb",
            this->runTime_.timeName(),
            this->mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        this->mesh_,
        dimensionedScalar("Gb", dimMass/dimLength/pow3(dimTime), Zero)
    );
    
    // Only calculate buoyancy if modification is enabled
    if (!buoyancyModification_)
    {
        return tGb;
    }

    // Look for density field in the database (created by interFoam)
    const volScalarField* rhoPtr = 
        this->mesh_.template cfindObject<volScalarField>("rho");
    
    if (!rhoPtr)
    {
        if (debug)
        {
            WarningInFunction
                << "Buoyancy modification enabled but density field 'rho' "
                << "not found in database. Returning zero buoyancy term." << endl;
        }
        return tGb;
    }
    
    // Get the density field
    const volScalarField& rho = *rhoPtr;
    
    // Calculate density gradient
    const volVectorField gradRho = fvc::grad(rho);
    
    // Calculate buoyancy production/destruction term
    // Gb = -(νt/σt) * (∇ρ · g)
    // This is equation (14) from the paper
    tGb.ref() = -(this->nut_/sigmaT_) * (gradRho & g_);
    
    if (debug)
    {
        Info<< "customkOmegaSST2::Gb() - "
            << "min: " << min(tGb()).value() 
            << " max: " << max(tGb()).value() << endl;
    }
    
    return tGb;
}


template<class BasicTurbulenceModel>
tmp<fvScalarMatrix> customkOmegaSST2<BasicTurbulenceModel>::kSource() const
{
    // Get the base class k source term
    tmp<fvScalarMatrix> tkSource = 
        kOmegaSSTBase<eddyViscosity<RASModel<BasicTurbulenceModel>>>::kSource();
    
    // Add buoyancy source term if enabled
    if (buoyancyModification_)
    {
        // Look for density field
        const volScalarField* rhoPtr = 
            this->mesh_.template cfindObject<volScalarField>("rho");
        
        if (rhoPtr)
        {
            const volScalarField& rho = *rhoPtr;
            
            // Calculate the buoyancy term
            volScalarField GbField = Gb();
            
            // Add buoyancy term as an explicit source
            // For incompressible interFoam, divide by density
            tkSource.ref() += GbField/rho;
            
            if (debug)
            {
                Info<< "customkOmegaSST2::kSource() - "
                    << "Buoyancy term added to k equation" << endl;
            }
        }
    }
    
    return tkSource;
}


template<class BasicTurbulenceModel>
void customkOmegaSST2<BasicTurbulenceModel>::correctNut(const volScalarField& S2)
{
    if (stressLimiter_)
    {
        // Larsen & Fuhrman (2018) stress-limiting modification
        // Equation (17) from the paper / Equation (A8) from Larsen & Fuhrman
        
        // Calculate strain rate magnitude: p0 = sqrt(2*|Sij|^2) = sqrt(S2)
        const volScalarField p0 = sqrt(S2);
        
        // Calculate rotation rate magnitude: pΩ = sqrt(2*|Ωij|^2)
        const volTensorField gradU = fvc::grad(this->U_);
        const volScalarField pOmega = sqrt(2.0)*mag(skew(gradU));
        
        // Get F23 (which includes F2 and optionally F3)
        const volScalarField F23 = this->F23();
        
        // Modified turbulent viscosity calculation
        // νt = a1*k / max(a1*ω, F2*sqrt(S2), a1*λ2*(p0/pΩ)*ω)
        // This prevents over-production in nearly potential flow regions
        
        // Calculate the denominator with three-way max
        volScalarField denominator = max
        (
            max
            (
                this->a1_*this->omega_,              // Standard term
                this->b1_*F23*p0                     // F2*sqrt(S2) term
            ),
            this->a1_*lambda2_*this->omega_*p0/     // Stress limiter term
            (pOmega + dimensionedScalar("small", pOmega.dimensions(), SMALL))
        );
        
        // Calculate turbulent viscosity
        this->nut_ = this->a1_*this->k_/denominator;
        
        if (debug)
        {
            Info<< "customkOmegaSST2::correctNut() - "
                << "Stress limiter applied" << endl;
            Info<< "    p0/pOmega ratio - "
                << "min: " << min(p0/(pOmega + SMALL)).value()
                << " max: " << max(p0/(pOmega + SMALL)).value() << endl;
        }
    }
    else
    {
        // Use base class implementation (standard k-omega SST)
        kOmegaSSTBase<eddyViscosity<RASModel<BasicTurbulenceModel>>>::correctNut(S2);
    }
    
    // Apply boundary conditions
    this->nut_.correctBoundaryConditions();
    fv::options::New(this->mesh_).correct(this->nut_);
    
    // Correct thermal diffusivity
    BasicTurbulenceModel::correctNut();
}


template<class BasicTurbulenceModel>
void customkOmegaSST2<BasicTurbulenceModel>::correctNut()
{
    correctNut(2*magSqr(symm(fvc::grad(this->U_))));
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class BasicTurbulenceModel>
customkOmegaSST2<BasicTurbulenceModel>::customkOmegaSST2
(
    const alphaField& alpha,
    const rhoField& rho,
    const volVectorField& U,
    const surfaceScalarField& alphaRhoPhi,
    const surfaceScalarField& phi,
    const transportModel& transport,
    const word& propertiesName,
    const word& type
)
:
    kOmegaSSTBase<eddyViscosity<RASModel<BasicTurbulenceModel>>>
    (
        type,
        alpha,
        rho,
        U,
        alphaRhoPhi,
        phi,
        transport,
        propertiesName
    ),
    buoyancyModification_
    (
        Switch::getOrAddToDict
        (
            "buoyancyModification",
            this->coeffDict_,
            true
        )
    ),
    stressLimiter_
    (
        Switch::getOrAddToDict
        (
            "stressLimiter",
            this->coeffDict_,
            true
        )
    ),
    sigmaT_
    (
        dimensioned<scalar>::getOrAddToDict
        (
            "sigmaT",
            this->coeffDict_,
            0.85  // Default value from Devolder et al.
        )
    ),
    lambda2_
    (
        dimensioned<scalar>::getOrAddToDict
        (
            "lambda2",
            this->coeffDict_,
            0.05  // Default value from Larsen & Fuhrman (2018)
        )
    ),
    g_
    (
        IOobject
        (
            "g",
            this->runTime_.constant(),
            this->mesh_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    )
{
    if (type == typeName)
    {
        this->printCoeffs(type);
        
        if (buoyancyModification_)
        {
            Info<< "    Buoyancy modification enabled (Devolder et al. 2017, 2018)" << endl;
            Info<< "        sigmaT = " << sigmaT_.value() << endl;
            Info<< "        g = " << g_.value() << endl;
        }
        
        if (stressLimiter_)
        {
            Info<< "    Stress limiter enabled (Larsen & Fuhrman 2018)" << endl;
            Info<< "        lambda2 = " << lambda2_.value() << endl;
        }
        
        // Check if density field exists (should be created by interFoam)
        const volScalarField* rhoPtr = 
            this->mesh_.template cfindObject<volScalarField>("rho");
        
        if (rhoPtr && buoyancyModification_)
        {
            Info<< "        Density field 'rho' found in database" << endl;
            Info<< "        rho min/max: " << min(*rhoPtr).value() 
                << " / " << max(*rhoPtr).value() << endl;
        }
        else if (buoyancyModification_ && !rhoPtr)
        {
            WarningInFunction
                << "Buoyancy modification enabled but density field 'rho' "
                << "not found at initialization. "
                << "This is normal if the solver hasn't created it yet." << endl;
        }
    }
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

template<class BasicTurbulenceModel>
bool customkOmegaSST2<BasicTurbulenceModel>::read()
{
    if (kOmegaSSTBase<eddyViscosity<RASModel<BasicTurbulenceModel>>>::read())
    {
        buoyancyModification_.readIfPresent("buoyancyModification", this->coeffDict());
        stressLimiter_.readIfPresent("stressLimiter", this->coeffDict());
        sigmaT_.readIfPresent(this->coeffDict());
        lambda2_.readIfPresent(this->coeffDict());
        
        if (debug)
        {
            Info<< "    Rereading modification parameters:" << endl;
            Info<< "        buoyancyModification = " << buoyancyModification_ << endl;
            Info<< "        stressLimiter = " << stressLimiter_ << endl;
            Info<< "        sigmaT = " << sigmaT_.value() << endl;
            Info<< "        lambda2 = " << lambda2_.value() << endl;
        }
        
        return true;
    }
    
    return false;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace RASModels
} // End namespace Foam

// ************************************************************************* //
