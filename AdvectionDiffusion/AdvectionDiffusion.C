// $Id$
//==============================================================================
//!
//! \file AdvectionDiffusion.C
//!
//! \date Jun 12 2012
//!
//! \author Arne Morten Kvarving / SINTEF
//!
//! \brief Integrand implementations for Advection-Diffusion problems.
//!
//==============================================================================

#include "AdvectionDiffusion.h"

#include "AnaSol.h"
#include "ElmNorm.h"
#include "Field.h"
#include "Fields.h"
#include "FiniteElement.h"
#include "Vec3Oper.h"

#include <algorithm>
#include <cmath>
#include <ext/alloc_traits.h>
#include <iostream>


AdvectionDiffusion::AdvectionDiffusion (unsigned short int n,
                                        AdvectionDiffusion::Stabilization s)
  : IntegrandBase(n), flux(nullptr), timeScale(1.0), order(1), stab(s),
    Cinv(5.0), Cbar(0.0), residualNorm(false), useModified(false)
{
  primsol.resize(1);

  registerVector("velocity1", &velocity[0]);
  registerVector("velocity2", &velocity[1]);
}


AdvectionDiffusion::~AdvectionDiffusion() = default;


int AdvectionDiffusion::getIntegrandType () const
{
  return stab == NONE ? STANDARD : SECOND_DERIVATIVES | ELEMENT_CORNERS;
}


LocalIntegral* AdvectionDiffusion::getLocalIntegral (size_t nen, size_t,
                                                     bool neumann) const
{
  ElementInfo* result = new ElementInfo(!neumann);
  result->rhsOnly = m_mode >= SIM::RHS_ONLY;
  result->resize(neumann ? 0 : 1, 1);
  result->redim(nen);

  if (stab != NONE) {
    result->eMs.resize(nen,nen);
    result->eSs.resize(nen);
    result->Cv.resize(nsd+1);
  }

  return result;
}


bool AdvectionDiffusion::evalInt (LocalIntegral& elmInt,
                                  const FiniteElement& fe,
                                  const Vec3& X) const
{
  ElementInfo& elMat = static_cast<ElementInfo&>(elmInt);
  elMat.iEl = fe.iel;
  elMat.hk = fe.h;

  const double f = source ? (*source)(X) : 0.0;

  if (!elMat.A.empty()) {
    // evaluate reaction field
    const double react = reaction ? (*reaction)(X) : 0.0;

    // evaluate advection field
    const Vec3 U = this->getAdvectionVelocity(fe, X);

    WeakOps::Laplacian(elMat.A[0], fe, props.getDiffusionConstant(X));
    if (reaction)
      WeakOps::Mass(elMat.A[0], fe, react);
    WeakOps::Advection(elMat.A[0], fe, U, props.getMassAdvectionConstant(), advForm);

    switch (stab) {
      case SUPG: addSUPG(elMat, fe, X, f, react, U); break;
      case  GLS: addGLS (elMat, fe, X, f, react, U); break;
      case   MS: addMS  (elMat, fe, X, f, react, U); break;
      case NONE: break;
    }
  }

  // Integrate source, if defined
  if (source)
    WeakOps::Source(elMat.b.front(), fe, f);

  return true;
}


void AdvectionDiffusion::addSUPG (ElementInfo& elMat,
                                  const FiniteElement& fe,
                                  const Vec3& X,
                                  const double f,
                                  const double react,
                                  const Vec3& U) const
{
  const double kappa = props.getDiffusionConstant(X);

  for (size_t i = 1; i <= fe.N.size(); i++)
    for (size_t j = 1; j <= fe.N.size(); j++) {
      double convV = 0, Lu = 0.0;
      for (size_t k = 1; k <= nsd; k++) {
        convV += U(k)*fe.dNdX(i,k);
        Lu += U(k)*fe.dNdX(j,k) - kappa*fe.d2NdX2(j,k,k);
        elMat.Cv(k) += U(k)*fe.detJxW;
      }
      Lu += react*fe.N(j);
      elMat.Cv(nsd+1) += fe.detJxW;
      elMat.eMs(i,j) += convV*Lu*fe.detJxW;
      if (source && j == 1)
        elMat.eSs(i) += convV*f*fe.detJxW;
    }
}


void AdvectionDiffusion::addGLS (ElementInfo& elMat,
                                 const FiniteElement& fe,
                                 const Vec3& X,
                                 const double f,
                                 const double react,
                                 const Vec3& U) const
{
  const double kappa = props.getDiffusionConstant(X);

  for (size_t i = 1; i <= fe.N.size(); i++)
    for (size_t j = 1; j <= fe.N.size(); j++) {
      double Lv = 0.0, Lu = 0.0;
      for (size_t k = 1; k <= nsd; k++) {
        Lv += U(k)*fe.dNdX(i,k) - kappa*fe.d2NdX2(i,k,k);
        Lu += U(k)*fe.dNdX(j,k) - kappa*fe.d2NdX2(j,k,k);
        elMat.Cv(k) += U[k-1]*fe.detJxW;
      }
      Lv += react*fe.N(i);
      Lu += react*fe.N(j);
      elMat.Cv(nsd+1) += fe.detJxW;
      elMat.eMs(i,j) += Lv*Lu*fe.detJxW;

      if (source && j == 1)
        elMat.eSs(i) += Lv*f*fe.detJxW;
    }
}


void AdvectionDiffusion::addMS (ElementInfo& elMat,
                                const FiniteElement& fe,
                                const Vec3& X,
                                const double f,
                                const double react,
                                const Vec3& U) const
{
  const double kappa = props.getDiffusionConstant(X);

  for (size_t i = 1; i <= fe.N.size(); i++)
    for (size_t j = 1; j <= fe.N.size(); j++) {
      double Lav = 0.0, Lu = 0.0;
      for (size_t k = 1; k <= nsd; k++) {
        Lav += -U(k)*fe.dNdX(i,k) - kappa*fe.d2NdX2(i,k,k);
        Lu  +=  U(k)*fe.dNdX(j,k) - kappa*fe.d2NdX2(j,k,k);
        elMat.Cv(k) += U[k-1]*fe.detJxW;
      }
      Lav += react*fe.N(i);
      Lu  += react*fe.N(j);
      elMat.Cv(nsd+1) += fe.detJxW;
      elMat.eMs(i,j)  -= Lav*Lu*fe.detJxW;
      if (source && j == 1)
        elMat.eSs(i)  -= Lav*f*fe.detJxW;
    }
}


bool AdvectionDiffusion::evalBou (LocalIntegral& elmInt,
                                  const FiniteElement& fe,
                                  const Vec3& X, const Vec3& normal) const
{
  if (!flux) {
    std::cerr <<" *** AdvectionDiffusion::evalBou: No fluxes."<< std::endl;
    return false;
  }

  ElmMats& elMat = static_cast<ElmMats&>(elmInt);
  if (elMat.b.empty()) {
    std::cerr <<" *** AdvectionDiffusion::evalBou: No load vector."<< std::endl;
    return false;
  }

  // Evaluate the Neumann value
  double T = (*flux)(X);

  // Integrate the Neumann value
  WeakOps::Source(elMat.b.front(), fe, T);

  return true;
}


bool AdvectionDiffusion::evalSol2 (Vector& s, const Vectors& eV,
                                   const FiniteElement& fe, const Vec3&) const
{
  return eV.empty() ? false : fe.dNdX.multiply(eV.front(),s,true);
}


std::string AdvectionDiffusion::getField1Name (size_t, const char* prefix) const
{
  if (!prefix)
    return "T";

  return prefix + std::string(" T");
}


std::string AdvectionDiffusion::getField2Name (size_t i,
                                               const char* prefix) const
{
  if (i > 2)
    return "";

  static const char* s[3] = { "T,x", "T,y", "T,z" };
  if (!prefix)
    return s[i];

  return prefix + std::string(" ") + s[i];
}


bool AdvectionDiffusion::finalizeElement (LocalIntegral& A)
{
  if (stab == NONE)
    return true;

  ElementInfo& E = static_cast<ElementInfo&>(A);

  // Compute stabilization parameter
  double tau = E.getTau(props.getDiffusionConstant(Vec3()), Cinv, order);

  E.eMs *= tau;
  E.eSs *= tau;

  tauE(E.iEl) = tau;

  // Add stabilization terms
  E.A[0] += E.eMs;
  E.b[0] += E.eSs;

  return true;
}


void AdvectionDiffusion::setNamedField (const std::string& name, Field* field)
{
  // Only the integrands that assemble the turbulent heat flux register
  // the turbulent viscosity, so the others ignore it, also in the norms
  if (name == "turbulent viscosity" && this->getNamedVector(name)) {
    nut.reset(field);
    // The simulator fills the nodal values of a dependency before it hands
    // the field over, and clears them without a new field
    nutTied = !nutv.empty();
  }
  else
    this->IntegrandBase::setNamedField(name, field);
}


void AdvectionDiffusion::setNamedFields (const std::string& name, Fields* field)
{
  if (name == "velocity1")
    uFields[0].reset(field);
  else if (name == "velocity2")
    uFields[1].reset(field);
}


Vec3 AdvectionDiffusion::getAdvectionVelocity (const FiniteElement& fe,
                                               const Vec3& X) const
{
  if (uFields[0]) {
    Vector u;
    uFields[0]->valueFE(fe, u);
    return Vec3(u);
  }
  else if (Uad)
    return (*Uad)(X);

  return Vec3();
}


const Field* AdvectionDiffusion::getNutField () const
{
  return nutTied && nutv.empty() ? nullptr : nut.get();
}


const Vector& AdvectionDiffusion::getElementNut (const LocalIntegral&) const
{
  static const Vector empty;
  return empty;
}


double AdvectionDiffusion::getTurbulentDiffusionConstant (const FiniteElement& fe,
                                                          const LocalIntegral& elmInt,
                                                          Vec3* grad) const
{
  const Vector& eNut = this->getElementNut(elmInt);
  if (grad)
    *grad = Vec3();

  // A dependency on a different basis comes as a field,
  // one on the same basis only as nodal values
  double nutp = 0.0;
  RealArray dnut;
  if (const Field* field = this->getNutField(); field) {
    nutp = field->valueFE(fe);
    if (grad) {
      Vector g;
      field->gradFE(fe, g);
      dnut = g;
    }
  }
  else if (!eNut.empty()) {
    nutp = fe.N.dot(eNut);
    if (grad)
      fe.dNdX.multiply(eNut, dnut, true);
  }
  else
    return 0.0;

  // The diffusion constant is linear in the turbulent viscosity
  const double scale = props.getTurbulentDiffusionConstant(1.0);
  if (grad)
    *grad = scale*Vec3(dnut);

  return scale*nutp;
}


double AdvectionDiffusion::ElementInfo::getTau (double kappa,
                                                double Cinv, int p) const
{
  // eqns (211)-(214)
  double mk = std::min(1.0/(3.0*p*p), 2.0/Cinv);

  // find mean element advection velocity
  double vel = 0.0;
  double Cvb = Cv(Cv.size());
  for (size_t k = 1; k < Cv.size(); k++)
    vel += pow(Cv(k)/Cvb,2.0);
  vel = sqrt(vel);

  double Xi = std::min(mk*vel*hk/(2.0*kappa),1.0);

  return hk/(2.0*vel)*Xi;
}


NormBase* AdvectionDiffusion::getNormIntegrand (AnaSol* asol) const
{
  return new AdvectionDiffusionNorm(*const_cast<AdvectionDiffusion*>(this), asol);
}


AdvectionDiffusionNorm::AdvectionDiffusionNorm (AdvectionDiffusion& p,
                                                AnaSol* a)
  : NormBase(p), anasol(a)
{
  nrcmp = myProblem.getNoFields(2);
}


bool AdvectionDiffusionNorm::evalInt (LocalIntegral& elmInt,
                                      const FiniteElement& fe,
                                      const Vec3& X) const
{
  ElmNorm& pnorm = static_cast<ElmNorm&>(elmInt);
  const AdvectionDiffusion& hep = static_cast<const AdvectionDiffusion&>(myProblem);

  // Evaluate the FE temperature and thermal conductivity at current point,
  // with the eddy diffusivity of a turbulence model
  double Th = fe.N.dot(elmInt.vec.front());
  Vec3 dKappaT;
  double kappa = hep.getFluidProperties().getDiffusionConstant(X) +
                 hep.getTurbulentDiffusionConstant(fe, elmInt, &dKappaT);

  // Evaluate the FE heat flux vector, gradU = dNdX^T * eV
  RealArray gradT;
  if (!fe.dNdX.multiply(elmInt.vec.front(),gradT,true))
    return false;

  size_t ip = 0;
  // Integrate the L2 norm, (T^h, T^h)
  pnorm[ip++] += Th*Th*fe.detJxW;

  Vec3 dT, dTh(gradT);
  // Integrate the energy norm, a(T^h,T^h)
  pnorm[ip++] += kappa*dTh*dTh*fe.detJxW;

  if (anasol && anasol->getScalarSecSol()) {
    dT = (*anasol->getScalarSecSol())(X);
    pnorm[ip++] += kappa*dT*dT*fe.detJxW;
    pnorm[ip++] += kappa*(dT-dTh)*(dT-dTh)*fe.detJxW;
  }

  if (anasol && anasol->getScalarSol()) {
    double T = (*anasol->getScalarSol())(X);
    pnorm[ip++] += T*T*fe.detJxW; // L2 norm of analytical solution
    pnorm[ip++] += (T-Th)*(T-Th)*fe.detJxW; // L2 norm of error
  }

  for (const Vector& psol : pnorm.psol)
    if (psol.empty()) { // residual
      double hess = 0.0;
      if (this->getIntegrandType() & Integrand::SECOND_DERIVATIVES) {
        const Vector& Tc = pnorm.vec.front();
        for (size_t j = 1; j <= fe.N.size(); j++)
          hess += fe.d2NdX2.trace(j) * Tc(j);
      }
      hess *= kappa;
      double f = hep.source ? (*hep.source)(X) : 0.0;
      Vec3 U = hep.getAdvectionVelocity(fe, X);
      double react = hep.reaction ? (*hep.reaction)(X) : 0.0;
      hess += dTh*(hep.getFluidProperties().getDiffusionGradient(X) + dKappaT);
      double res = f + hess - U*dTh - react*Th;
      double kk;
      if (hep.useModifiedElmSize()) {
        if (hep.getCbar() > 0.0)
          kk = std::min(fe.h/sqrt(kappa), 1.0/sqrt(hep.getCbar()));
        else
          kk = fe.h/sqrt(kappa);
      } else
        kk = fe.h;
      pnorm[ip++] += kk*kk*f*f*fe.detJxW;
      pnorm[ip++] += kk*kk*res*res*fe.detJxW;
      pnorm[ip++] += kk*kk*hess*hess*fe.detJxW;
      if (anasol && anasol->getScalarSecSol())
        ++ip; // effectivity index
    } else {
      Vec3 dTr;
      for (size_t k = 0; k < hep.nsd; k++)
        dTr[k] += psol.dot(fe.N,k,hep.nsd);

      pnorm[ip++] += kappa*dTr*dTr*fe.detJxW;
      // Recovery based estimate
      pnorm[ip++] += kappa*(dTr-dTh)*(dTr-dTh)*fe.detJxW;

      if (anasol && anasol->getScalarSecSol()) {
        pnorm[ip++] += kappa*(dT-dTr)*(dT-dTr)*fe.detJxW;
        ++ip; // effectivity index
      }
    }

  return true;
}


bool AdvectionDiffusionNorm::finalizeElement (LocalIntegral& elmInt)
{
  if (!anasol) return true;

  ElmNorm& pnorm = static_cast<ElmNorm&>(elmInt);

  // Evaluate local effectivity indices as a(e^r,e^r)/a(e,e)
  // with e^r = u^r - u^h  and  e = u - u^h
  size_t g = 2;
  for (size_t ip = this->getNoFields(1); ip < pnorm.size(); ip += 4)
    if (this->getNoFields(g++) == 4)
      pnorm[ip+3] = pnorm[ip+1] / pnorm[3];

  return true;
}


size_t AdvectionDiffusionNorm::getNoFields (int group) const
{
  if (group < 1)
    return this->NormBase::getNoFields();
  else if (group == 1)
    return anasol ? 6 : 2;
  else if (anasol)
    return 4;

  const AdvectionDiffusion& hep = static_cast<const AdvectionDiffusion&>(myProblem);
  return hep.doResidualNorm() ? 3 : 2;
}


std::string AdvectionDiffusionNorm::getName (size_t i, size_t j,
                                             const char* prefix) const
{
  static const char* s[] = {
    "(T^h,T^h)^0.5",
    "a(T^h,T^h)^0.5",
    "a(T,T)^0.5",
    "a(e,e)^0.5, e=T-T^h",
    "(T,T)^0.5",
    "(e,e)^0.5, e=T-T^h",
  };

  static const char* rec[] = {
    "a(T^r,T^r)^0.5",
    "a(e,e)^0.5, e=T^r-T^h",
    "a(e,e)^0.5, e=T-T^r",
    "effectivity index",
  };

  static const char* res[] = {
    "h^2 |(f_T^h)|",
    "|T^h|_res",
    "h^2 |kappa nabla^2 T^h|_L2",
    "effectivity index",
    "h^2 |div kappa grad T^h|_L2",
  };

  const AdvectionDiffusion& hep = static_cast<const AdvectionDiffusion&>(myProblem);
  const char** n = s;
  if (i > 1) {
    if (hep.doResidualNorm()) {
      n = res;
      if (j == 3 && (hep.getFluidProperties().kappaFunc() ||
                     hep.getNutField() || !hep.nutv.empty()))
        j = 5;
    } else
      n = rec;
  }

  if (!prefix)
    return n[j-1];

  return prefix + std::string(" ") + n[j-1];
}


int AdvectionDiffusionNorm::getIntegrandType () const
{
  const AdvectionDiffusion& hep = static_cast<const AdvectionDiffusion&>(myProblem);
  return hep.doResidualNorm() ? SECOND_DERIVATIVES | ELEMENT_CORNERS : STANDARD;
}


bool AdvectionDiffusion::Robin::evalBou (LocalIntegral& elmInt,
                                         const FiniteElement& fe, const Vec3& X,
                                         const Vec3& normal) const
{
  if (integrand.getAdvForm() != WeakOperators::CONSERVATIVE) {
    std::cerr << "Robin boundary conditions only implemented for conservative form." << std::endl;
    return false;
  }

  Vec3 ax = alpha ? (*alpha)(X) : Vec3(1.0, 1.0, 1.0);
  if (g)
    ax[1] = (*g)(X);

  ElmMats& elMat = static_cast<ElmMats&>(elmInt);
  elMat.A[0].outer_product(fe.N, fe.N, true, fe.detJxW * ax[0]); // mass
  elMat.b[0].add(fe.N, fe.detJxW * ax[1]); // source

  return true;
}
