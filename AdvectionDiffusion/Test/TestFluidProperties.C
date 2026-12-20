//==============================================================================
//!
//! \file TestFluidProperties.C
//!
//! \date Oct 8 2014
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Tests for fluid properties for advection diffusion problems.
//!
//==============================================================================

#include "ADFluidProperties.h"
#include "IFEM.h"
#include <tinyxml2.h>

#include <iostream>
#include <sstream>
#include <string>

#include "Vec3.h"

#include "Catch2Support.h"


TEST_CASE("TestADFluidProperties.Physical")
{
  tinyxml2::XMLDocument doc;
  doc.Parse("<fluidproperties rho=\"2.0\" kappa=\"3.0\" C=\"4.0\"/>");
  AD::FluidProperties props;
  props.parse(doc.RootElement());

  REQUIRE_THAT(props.getMassDensity(), WithinRel(2.0));
  REQUIRE_THAT(props.getDiffusivity(), WithinRel(3.0));
  REQUIRE_THAT(props.getHeatCapacity(), WithinRel(4.0));
  REQUIRE_THAT(props.getReactionConstant(Vec3()), WithinRel(4.0));
}


TEST_CASE("TestADFluidProperties.PrRa")
{
  tinyxml2::XMLDocument doc;
  doc.Parse("<fluidproperties type=\"Pr/Ra\" Pr=\"2.0\" Ra=\"3.0\"/>");
  AD::FluidProperties props;
  props.parse(doc.RootElement());

  REQUIRE_THAT(props.getPrandtlNumber(), WithinRel(2.0));
  REQUIRE_THAT(props.getRayleighNumber(), WithinRel(3.0));
  REQUIRE_THAT(props.getReactionConstant(Vec3()), WithinRel(1.0));
}


TEST_CASE("TestADFluidProperties.DiffusionGradient")
{
  const Vec3 X(0.3, 0.7);

  // A constant diffusivity
  tinyxml2::XMLDocument cdoc;
  cdoc.Parse("<fluidproperties kappa=\"3.0\"/>");
  AD::FluidProperties constant;
  constant.parse(cdoc.RootElement());
  REQUIRE(constant.getDiffusionGradient(X).length() == 0.0);

  // A diffusivity varying in space, with the physical scaling
  const char* kappa = "<kappa type=\"expression\">1.0 + 2.0*x + 3.0*y</kappa>";
  tinyxml2::XMLDocument pdoc;
  pdoc.Parse((std::string("<fluidproperties>") + kappa +
              "</fluidproperties>").c_str());
  AD::FluidProperties physical;
  physical.parse(pdoc.RootElement());
  REQUIRE_THAT(physical.getDiffusionConstant(X), WithinRel(3.7));
  const Vec3 dK = physical.getDiffusionGradient(X);
  REQUIRE_THAT(dK.x, WithinRel(2.0));
  REQUIRE_THAT(dK.y, WithinRel(3.0));

  // The Prandtl-Rayleigh scaling fixes the diffusion constant at one
  tinyxml2::XMLDocument rdoc;
  rdoc.Parse((std::string("<fluidproperties type=\"prandtlrayleigh\" Pr=\"2.0\""
                          " Ra=\"3.0\">") + kappa +
              "</fluidproperties>").c_str());
  AD::FluidProperties prra;
  prra.parse(rdoc.RootElement());
  REQUIRE_THAT(prra.getDiffusionConstant(X), WithinRel(1.0));
  REQUIRE(prra.getDiffusionGradient(X).length() == 0.0);
}


TEST_CASE("TestADFluidProperties.TurbulentDiffusion")
{
  // The eddy diffusivity nut/Prt in the units of the diffusion constant,
  // which are those of a conductivity with the physical scaling
  tinyxml2::XMLDocument pdoc;
  pdoc.Parse("<fluidproperties rho=\"2.0\" kappa=\"3.0\" C=\"4.0\" Prt=\"0.8\"/>");
  AD::FluidProperties physical;
  physical.parse(pdoc.RootElement());
  REQUIRE_THAT(physical.getTurbulentPrandtlNumber(), WithinRel(0.8));
  REQUIRE_THAT(physical.getTurbulentDiffusionConstant(0.1),
               WithinRel(2.0*4.0*0.1/0.8));

  tinyxml2::XMLDocument rdoc;
  rdoc.Parse("<fluidproperties type=\"prandtlrayleigh\" Pr=\"2.0\" Ra=\"3.0\"/>");
  AD::FluidProperties scaled;
  scaled.parse(rdoc.RootElement());
  REQUIRE_THAT(scaled.getTurbulentPrandtlNumber(), WithinRel(0.85));
  REQUIRE_THAT(scaled.getTurbulentDiffusionConstant(0.1),
               WithinRel(0.1/0.85));
}


TEST_CASE("TestADFluidProperties.PrintTurbulentPrandtl")
{
  // The turbulent Prandtl number is only printed when it is used
  AD::FluidProperties props;
  auto&& printed = [&props]()
  {
    std::stringstream str;
    IFEM::cout.setStream(str);
    props.printLog();
    IFEM::cout.setStream(std::cout);
    return str.str().find("Turbulent Prandtl number") != std::string::npos;
  };

  REQUIRE_FALSE(props.isTurbulent());
  REQUIRE_FALSE(printed());
  props.setTurbulent(true);
  REQUIRE(props.isTurbulent());
  REQUIRE(printed());
}
