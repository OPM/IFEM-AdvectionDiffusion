//==============================================================================
//!
//! \file TestAdvectionDiffusionNorm.C
//!
//! \date Dec 19 2026
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Tests for the norms of the Advection-Diffusion integrand.
//!
//==============================================================================

#include "AdvectionDiffusion.h"
#include "ADFluidProperties.h"

#include "ElmNorm.h"
#include "FiniteElement.h"
#include "Vec3.h"

#include "Catch2Support.h"

#include <tinyxml2.h>


TEST_CASE("TestAdvectionDiffusionNorm.ResidualDiffusivity")
{
  // A temperature with the gradient (1,0) and no second derivatives, at rest
  // and without a source, such that the residual is the gradient of the
  // diffusivity 1 + x along it, which is 1, or none with the Prandtl-Rayleigh
  // scaling, which fixes the diffusivity at one.
  const bool prra = GENERATE(false, true);
  CAPTURE(prra);
  AdvectionDiffusion ad(2);
  tinyxml2::XMLDocument doc;
  doc.Parse(prra ? "<fluidproperties type='prandtlrayleigh' Pr='0.7' Ra='1.0'>"
                   "<kappa type='expression'>1.0 + x</kappa></fluidproperties>"
                 : "<fluidproperties>"
                   "<kappa type='expression'>1.0 + x</kappa></fluidproperties>");
  ad.getFluidProperties().parse(doc.RootElement());
  AdvectionDiffusionNorm norm(ad);

  FiniteElement fe(2);
  fe.dNdX.resize(2,2);
  fe.dNdX(1,1) = 1.0;
  fe.detJxW = 1.0;
  fe.h = 0.5;

  // The primary norms, and the source, residual and diffusion of the residual
  const size_t ip = norm.getNoFields(1);
  ElmNorm pnorm(ip + 3);
  pnorm.vec = {Vector(std::vector<double>{1.0, 0.0})};
  pnorm.psol.resize(1);

  REQUIRE(norm.evalInt(pnorm,fe,Vec3(0.3,0.4)));
  // h^2*res^2*detJxW
  const double res = prra ? 0.0 : 1.0;
  CHECK_THAT(pnorm[ip+1], WithinAbs(0.5*0.5*res*res, 1.0e-14));
  CHECK_THAT(pnorm[ip+2], WithinAbs(0.5*0.5*res*res, 1.0e-14));
}
