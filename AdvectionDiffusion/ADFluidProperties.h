// $Id$
//==============================================================================
//!
//! \file ADFluidProperties.h
//!
//! \date Aug 11 2015
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Class for Advection-Diffusion fluid properties.
//!
//==============================================================================

#ifndef _AD_FLUID_PROPERTIES_H
#define _AD_FLUID_PROPERTIES_H

#include <memory>
#include <string>

class RealFunc;
class Vec3;
namespace tinyxml2 { class XMLElement; }

namespace AD {

/*!
  \brief Class representing fluid properties for advection-diffusion problems.
*/

class FluidProperties
{
public:
  //! \brief Enumeration of available scalings
  enum Scaling {
    PHYSICAL, //!< physical dimensions.
    PR_RA     //!< Prandtl/Rayleigh scaling.
  };

  //! \brief Empty constructor.
  FluidProperties();

  //! \brief Destructor.
  ~FluidProperties();

  //! \brief Parses material parameters from an XML element.
  void parse(const tinyxml2::XMLElement*);

  //! \brief Prints out fluid properties to the log stream.
  void printLog() const;

  //! \brief Returns the mass density.
  double getMassDensity() const { return rho; }

  //! \brief Returns thermal diffusivity.
  double getDiffusivity() const { return kappa; }

  //! \brief Returns heat capacity.
  double getHeatCapacity() const { return C; }

  //! \brief Returns Prandtl number.
  double getPrandtlNumber() const { return Pr; }

  //! \brief Returns the turbulent Prandtl number.
  double getTurbulentPrandtlNumber() const { return Prt; }

  //! \brief Marks the fluid as coupled to a turbulence model.
  //! \details The turbulent Prandtl number is printed with the properties
  //! only when it is used.
  void setTurbulent(bool on) { turbulent = on; }
  //! \brief Returns \e true if the fluid is coupled to a turbulence model.
  bool isTurbulent() const { return turbulent; }

  //! \brief Return Rayleigh number.
  double getRayleighNumber() const { return Ra; }

  //! \brief Returns the thermal expansion coefficient.
  double getExpansion() const { return alpha; }

  //! \brief Return mass and advection constant according to scaling.
  double getMassAdvectionConstant() const;

  //! \brief Returns the diffusion constant according to scaling.
  double getDiffusionConstant(const Vec3& X) const;

  //! \brief Returns the gradient of the diffusion constant according to
  //! scaling.
  //! \details Zero unless the diffusivity is a function, and with the
  //! Prandtl-Rayleigh scaling, which fixes the diffusion constant at one.
  Vec3 getDiffusionGradient(const Vec3& X) const;

  //! \brief Returns the turbulent diffusion constant according to scaling.
  //! \param[in] nut Turbulent (eddy) viscosity
  //! \details The turbulent heat flux is modelled by the gradient diffusion
  //! hypothesis, with the eddy diffusivity nut/Prt, in the units of the
  //! diffusion constant.
  double getTurbulentDiffusionConstant(double nut) const
  { return this->getMassAdvectionConstant()*nut/Prt; }

  //! \brief Returns the reaction constant according to scaling.
  double getReactionConstant(const Vec3& X) const;

  //! \brief Get thermal expansion term
  //! \param[in] T Temperature
  double getThermalExpansion(double T) const;

  //! \brief Returns kappa function.
  const RealFunc* kappaFunc() const
  { return kappaF.get(); }

  //! \brief Returns a new copy of kappa function.
  RealFunc* newKappaFunc() const;

protected:
  // Physical properties (constant)
  double rho;   //!< Mass density
  double kappa; //!< Thermal diffusivity
  double alpha; //!< Thermal expansion coefficient
  double C;     //!< Heat capacity

  //! \brief Struct holding a function definition.
  struct FuncDef {
    std::string type; //!< Type of the function
    std::string def; //!< Textual definition of the function
  };

  double Ra; //!< Rayleigh number
  FuncDef RaFdef; //!< Definition of Rayleigh number as a function
  std::unique_ptr<RealFunc> RaF; //!< Rayleigh number as a function
  FuncDef kappaFdef; //!< Definition of kappa as a function
  std::unique_ptr<RealFunc> kappaF; //!< Scalar thermal diffusivity as a function
  double Pr; //!< Prandtl number
  double Prt; //!< Turbulent Prandtl number
  bool turbulent; //!< True if coupled to a turbulence model

  Scaling scaling; //!< Scaling to use.
};

}

#endif
