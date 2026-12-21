//==============================================================================
//!
//! \file TestAdvectionDiffusionBDF.C
//!
//! \date Dec 21 2026
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Tests for the BDF integrand of advection-diffusion problems.
//!
//==============================================================================

#include "AdvectionDiffusionBDF.h"

#include "ElmNorm.h"
#include "Field.h"
#include "FiniteElement.h"
#include "MatVec.h"
#include "StabilizationUtils.h"
#include "TimeDomain.h"
#include "Vec3.h"

#include "Catch2Support.h"

#include <memory>
#include <string>
#include <tinyxml2.h>
#include <vector>


namespace {

//! \brief A scalar field of a given value and gradient everywhere.
class PointField : public Field
{
public:
  //! \brief The constructor sets the value and the gradient.
  explicit PointField(double v, const Vec3& g = Vec3()) : value(v), grad(g) {}

  //! \brief Returns the value in a node.
  double valueNode(size_t) const override { return value; }
  //! \brief Returns the value in an integration point.
  double valueFE(const ItgPoint&) const override { return value; }
  //! \brief Returns the gradient in an integration point.
  bool gradFE(const ItgPoint&, Vector& g) const override
  {
    g = {grad.x, grad.y};
    return true;
  }

private:
  double value; //!< The value of the field
  Vec3 grad; //!< The gradient of the field
};


//! \brief Sets the fluid properties rho = 2, C = 4 and Prt = 0.8,
//! for which the turbulent diffusion constant is 10*nut.
//! \param itg The integrand
//! \param kappa The thermal conductivity
void setProps (AdvectionDiffusionBDF& itg, double kappa)
{
  tinyxml2::XMLDocument doc;
  doc.Parse(("<fluidproperties rho='2.0' C='4.0' Prt='0.8' kappa='" +
             std::to_string(kappa) + "'/>").c_str());
  itg.getFluidProperties().parse(doc.RootElement());
}


//! \brief Hands a turbulent viscosity over as a dependency would.
//! \details A dependency on a different basis comes as a field,
//! one on the same basis only as nodal values.
//! \param itg The integrand
//! \param sameBasis True for a dependency on the same basis
//! \param nodal Nodal values of the turbulent viscosity
//! \param fe The value of the turbulent viscosity in the point
//! \param grad The gradient of the turbulent viscosity
void setNut (AdvectionDiffusionBDF& itg, bool sameBasis,
             const std::vector<double>& nodal, double fe, const Vec3& grad)
{
  // The simulator hands a dependency over only to an integrand
  // with a vector of its name
  Vector* nutv = itg.getNamedVector("turbulent viscosity");
  REQUIRE(nutv);
  if (sameBasis)
    *nutv = nodal;
  else
    itg.setNamedField("turbulent viscosity", new PointField(fe, grad));
  REQUIRE_FALSE(itg.canReuseLinearOperator());
}


//! \brief Sets the solutions and the advecting velocity of a linear triangle.
//! \param itg The integrand
//! \param T The current temperature
void setSolutions (AdvectionDiffusionBDF& itg,
                   const std::vector<double>& T = std::vector<double>(3, 0.0))
{
  itg.getSolution(0) = T;
  itg.getSolution(1) = std::vector<double>{1.0, 2.0, 4.0};
  *itg.getNamedVector("velocity1") = std::vector<double>{1.0, 0.5, 2.0,
                                                         -0.5, 0.5, 1.0};
  *itg.getNamedVector("velocity2") = Vector(6);
}


//! \brief Returns one integration point of a linear triangle.
FiniteElement trianglePoint ()
{
  const size_t nen = 3;
  FiniteElement fe(nen);
  fe.N = {0.2, 0.3, 0.5};
  fe.dNdX.resize(nen,2);
  fe.dNdX(1,1) = -1.0; fe.dNdX(1,2) = -1.0;
  fe.dNdX(2,1) =  1.0;
  fe.dNdX(3,2) =  1.0;
  fe.d2NdX2.resize(nen,2,2);
  fe.G.resize(2,2);
  fe.G(1,1) = fe.G(2,2) = 4.0;
  fe.detJxW = 0.5;
  fe.h = 1.0;
  return fe;
}


//! \brief Integrates one point of a linear triangle with an advecting
//! velocity and a temperature of the previous step.
//! \param itg The integrand
//! \param[out] A The element matrix
//! \param[out] b The element vector
void integrate (AdvectionDiffusionBDF& itg, Matrix& A, Vector& b)
{
  setSolutions(itg);
  std::unique_ptr<LocalIntegral> elm(itg.getLocalIntegral(3, 0, false));
  auto& E = static_cast<AdvectionDiffusion::ElementInfo&>(*elm);
  REQUIRE(itg.initElement({0, 1, 2}, *elm));

  const FiniteElement fe = trianglePoint();
  TimeDomain time;
  time.dt = 0.1;
  // evalInt reads the time of the point, so it must be a Vec4
  REQUIRE(itg.evalInt(*elm, fe, time, Vec4(0.3,0.2,0.0,0.0)));
  REQUIRE(itg.finalizeElement(*elm));
  A = E.A.front();
  b = E.b.front();
}


//! \brief Integrates the norms of one point of a linear triangle.
//! \details The temperature 1, 2, 4 has the gradient (1, 3).
//! \param itg The integrand
//! \return The energy norm a(T^h,T^h) followed by the residual norms
std::vector<double> integrateNorm (AdvectionDiffusionBDF& itg)
{
  itg.setResidualNorm(true);
  setSolutions(itg, {1.0, 2.0, 4.0});
  std::unique_ptr<NormBase> norm(itg.getNormIntegrand());
  // One empty projection gives the residual norms
  norm->initProjection(1);
  LocalIntegral* elm = norm->getLocalIntegral(3, 0, false);
  REQUIRE(elm);
  REQUIRE(norm->initElement({0, 1, 2}, *elm));

  const FiniteElement fe = trianglePoint();
  TimeDomain time;
  time.dt = 0.1;
  REQUIRE(norm->evalInt(*elm, fe, time, Vec4(0.3,0.2,0.0,0.0)));
  const ElmNorm& pnorm = static_cast<const ElmNorm&>(*elm);
  std::vector<double> result;
  for (size_t i = 1; i < pnorm.size(); i++)
    result.push_back(pnorm[i]);
  elm->destruct();
  return result;
}

}


TEST_CASE("TestAdvectionDiffusionBDF.TurbulentDiffusivity")
{
  // The turbulent heat diffusivity rho*C*nut/Prt adds to the conductivity
  // kappa, here 10*0.1 = 1 to 3, also in the stabilization
  const bool supg = GENERATE(false, true);
  const bool sameBasis = GENERATE(false, true);
  CAPTURE(supg, sameBasis);
  const int type = supg ? AdvectionDiffusion::SECOND_DERIVATIVES
                        : AdvectionDiffusion::STANDARD;

  AdvectionDiffusionBDF turbulent(2, TimeIntegration::BE, type);
  setProps(turbulent, 3.0);
  setNut(turbulent, sameBasis, {0.1, 0.1, 0.1}, 0.1, Vec3());

  AdvectionDiffusionBDF effective(2, TimeIntegration::BE, type);
  setProps(effective, 4.0);

  Matrix At, Ae;
  Vector bt, be;
  integrate(turbulent, At, bt);
  integrate(effective, Ae, be);

  REQUIRE(At.rows() == 3);
  for (size_t i = 1; i <= 3; i++) {
    REQUIRE_THAT(bt(i), WithinAbs(be(i), 1.0e-12));
    for (size_t j = 1; j <= 3; j++)
      REQUIRE_THAT(At(i,j), WithinAbs(Ae(i,j), 1.0e-12));
  }
}


TEST_CASE("TestAdvectionDiffusionBDF.TurbulentDiffusivityGradient")
{
  // The SUPG residual of the diffusion is -div((kappa+kappaT) grad N_j),
  // so a varying eddy viscosity adds -grad(kappaT).grad(N_j) to it.
  // The nodal values 0.1, 0.3, 0.2 give 0.21 in the point and the
  // gradient (0.2, 0.1), so grad(kappaT) = (2, 1).
  const bool sameBasis = GENERATE(false, true);
  CAPTURE(sameBasis);
  const int type = AdvectionDiffusion::SECOND_DERIVATIVES;

  AdvectionDiffusionBDF varying(2, TimeIntegration::BE, type);
  setProps(varying, 3.0);
  setNut(varying, sameBasis, {0.1, 0.3, 0.2}, 0.21, Vec3(0.2, 0.1, 0.0));

  AdvectionDiffusionBDF uniform(2, TimeIntegration::BE, type);
  setProps(uniform, 3.0);
  setNut(uniform, sameBasis, {0.21, 0.21, 0.21}, 0.21, Vec3());

  Matrix Av, Au;
  Vector bv, bu;
  integrate(varying, Av, bv);
  integrate(uniform, Au, bu);

  // The SUPG test function is tau*U.grad(N_i), U = (1.05, 0.45) in the point
  Matrix G(2,2);
  G(1,1) = G(2,2) = 4.0;
  const double tau = StabilizationUtils::getTauPt(0.1, 3.0 + 10.0*0.21,
                                                  Vector(std::vector<double>{1.05, 0.45}),
                                                  G);
  const std::vector<double> UdN = {-1.5, 1.05, 0.45};
  const std::vector<double> dKdN = {-3.0, 2.0, 1.0};

  REQUIRE(Av.rows() == 3);
  for (size_t i = 1; i <= 3; i++) {
    REQUIRE_THAT(bv(i), WithinAbs(bu(i), 1.0e-12));
    for (size_t j = 1; j <= 3; j++)
      REQUIRE_THAT(Av(i,j) - Au(i,j),
                   WithinAbs(-tau*0.5*UdN[i-1]*dKdN[j-1], 1.0e-12));
  }
}


TEST_CASE("TestAdvectionDiffusionBDF.ClearedDependency")
{
  // The simulator clears the nodal values of an empty dependency without
  // handing over a new field, so the field it made before is stale
  const bool supg = GENERATE(false, true);
  CAPTURE(supg);
  const int type = supg ? AdvectionDiffusion::SECOND_DERIVATIVES
                        : AdvectionDiffusion::STANDARD;

  AdvectionDiffusionBDF cleared(2, TimeIntegration::BE, type);
  setProps(cleared, 3.0);
  Vector* nutv = cleared.getNamedVector("turbulent viscosity");
  REQUIRE(nutv);
  *nutv = std::vector<double>(4, 0.1);
  cleared.setNamedField("turbulent viscosity", new PointField(0.1));
  nutv->clear();

  AdvectionDiffusionBDF laminar(2, TimeIntegration::BE, type);
  setProps(laminar, 3.0);

  Matrix Ac, Al;
  Vector bc, bl;
  integrate(cleared, Ac, bc);
  integrate(laminar, Al, bl);

  REQUIRE(Ac.rows() == 3);
  for (size_t i = 1; i <= 3; i++) {
    REQUIRE_THAT(bc(i), WithinAbs(bl(i), 1.0e-12));
    for (size_t j = 1; j <= 3; j++)
      REQUIRE_THAT(Ac(i,j), WithinAbs(Al(i,j), 1.0e-12));
  }
}


TEST_CASE("TestAdvectionDiffusionBDF.TurbulentNorms")
{
  // The norms use the effective conductivity kappa + kappaT,
  // and the residual the gradient of kappaT
  const bool sameBasis = GENERATE(false, true);
  CAPTURE(sameBasis);
  const int type = AdvectionDiffusion::SECOND_DERIVATIVES;

  SECTION("Uniform") {
    // kappaT = 10*0.1 = 1, so the norms are those of kappa = 4
    AdvectionDiffusionBDF turbulent(2, TimeIntegration::BE, type);
    setProps(turbulent, 3.0);
    setNut(turbulent, sameBasis, {0.1, 0.1, 0.1}, 0.1, Vec3());
    AdvectionDiffusionBDF effective(2, TimeIntegration::BE, type);
    setProps(effective, 4.0);

    const std::vector<double> nt = integrateNorm(turbulent);
    const std::vector<double> ne = integrateNorm(effective);
    REQUIRE(nt.size() == 4);
    REQUIRE_THAT(nt[0], WithinRel(4.0*10.0*0.5));
    for (size_t i = 0; i < nt.size(); i++)
      REQUIRE_THAT(nt[i], WithinAbs(ne[i], 1.0e-12));
  }

  SECTION("Varying") {
    // grad(kappaT) = (2, 1) adds 2*1 + 1*3 = 5 to div(kappa grad T^h),
    // which is zero for a linear temperature and constant conductivity
    AdvectionDiffusionBDF varying(2, TimeIntegration::BE, type);
    setProps(varying, 3.0);
    setNut(varying, sameBasis, {0.1, 0.3, 0.2}, 0.21, Vec3(0.2, 0.1, 0.0));

    const std::vector<double> nv = integrateNorm(varying);
    REQUIRE(nv.size() == 4);
    REQUIRE_THAT(nv[0], WithinRel((3.0 + 10.0*0.21)*10.0*0.5));
    REQUIRE_THAT(nv[3], WithinRel(5.0*5.0*0.5));
  }
}


TEST_CASE("TestAdvectionDiffusionBDF.OnlyBDFIsTurbulent")
{
  // Only the BDF integrand assembles the turbulent heat flux,
  // so the others must not use the turbulent viscosity, also in the norms
  AdvectionDiffusion stationary(2);
  REQUIRE_FALSE(stationary.getNamedVector("turbulent viscosity"));
  stationary.setNamedField("turbulent viscosity", new PointField(0.1));
  REQUIRE(stationary.canReuseLinearOperator());

  std::unique_ptr<LocalIntegral> elm(stationary.getLocalIntegral(3, 0, false));
  REQUIRE(stationary.getTurbulentDiffusionConstant(trianglePoint(), *elm) == 0.0);

  AdvectionDiffusionBDF bdf(2, TimeIntegration::BE);
  REQUIRE(bdf.getNamedVector("turbulent viscosity"));
}
