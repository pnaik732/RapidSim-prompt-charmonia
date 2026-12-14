// XtoD0D0bar0pi0.cpp
// Paras Naik with assistance from Jeremy Dalseno 

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TTree.h"
#include "TPaveStats.h"

#include "EvtGen/EvtGen.hh"

#include "EvtGenBase/EvtConst.hh"
#include "EvtGenBase/EvtDecayTable.hh"
#include "EvtGenBase/EvtMTRandomEngine.hh"
#include "EvtGenBase/EvtParticle.hh"
#include "EvtGenBase/EvtParticleFactory.hh"
#include "EvtGenBase/EvtRandom.hh"
#include "EvtGenBase/EvtRandomEngine.hh"
#include "EvtGenBase/EvtSimpleRandomEngine.hh"
#include "EvtGenBase/EvtVector4C.hh"
#include "EvtGenBase/EvtVector4R.hh"
#include "EvtGenBase/EvtComplex.hh"
#include "EvtGenModels/EvtXtoD0D0Bpi0.hh"

namespace {

struct DalitzKinematics {
  bool valid = false;
  double s12 = 0.0;
  double s23 = 0.0;
  double s13 = 0.0;
  double s23_lo = 0.0;
  double s23_hi = 0.0;
  double E1 = 0.0;
  double E2 = 0.0;
  double E3 = 0.0;
  double p1 = 0.0;
  double p2 = 0.0;
  double p3 = 0.0;
  double cosTh_D0D0B = 0.0;
  double cosTh_D0pi0 = 0.0;
  double cosTh_D0Bpi0 = 0.0;
  double sin13 = 0.0;
  double Delta_E = 0.0;
  double Delta_m = 0.0;
  double cosHel_D0pi0 = 0.0;
};

double CalcCosABUnclamped(double Ea, double ma, double Eb, double mb, double sab)
{
  const double pa2 = Ea * Ea - ma * ma;
  const double pb2 = Eb * Eb - mb * mb;
  if (pa2 <= 0.0 || pb2 <= 0.0) return 0.0;
  return (2.0 * Ea * Eb + ma * ma + mb * mb - sab) / (2.0 * std::sqrt(pa2 * pb2));
}

bool ComputeDalitzKinematics(
    double s12, double s23,
    double M, double m1, double m2, double m3,
    const EvtXtoD0D0Bpi0* model,
    DalitzKinematics& out)
{
  out.valid = false;
  const double s12_min = (m1 + m2) * (m1 + m2);
  const double s12_max = (M - m3) * (M - m3);
  if (s12 <= s12_min || s12 >= s12_max) return false;

  model->getDalitzLimits(s12, M, m1, m2, m3, out.s23_lo, out.s23_hi);
  if (s23 <= out.s23_lo || s23 >= out.s23_hi) return false;

  const double sumM2 = M * M + m1 * m1 + m2 * m2 + m3 * m3;
  const double s13 = sumM2 - s12 - s23;
  if (s13 <= 0.0) return false;

  const double E3 = (M * M + m3 * m3 - s12) / (2.0 * M);
  const double E1 = (M * M + m1 * m1 - s23) / (2.0 * M);
  const double E2 = M - E1 - E3;
  const double p1 = std::sqrt(std::max(0.0, E1 * E1 - m1 * m1));
  const double p2 = std::sqrt(std::max(0.0, E2 * E2 - m2 * m2));
  const double p3 = std::sqrt(std::max(0.0, E3 * E3 - m3 * m3));

  out.valid = true;
  out.s12 = s12;
  out.s23 = s23;
  out.s13 = s13;
  out.E1 = E1;
  out.E2 = E2;
  out.E3 = E3;
  out.p1 = p1;
  out.p2 = p2;
  out.p3 = p3;
  out.cosTh_D0D0B  = std::max(-1.0, std::min(1.0, CalcCosABUnclamped(E1, m1, E3, m3, s13)));
  out.cosTh_D0pi0  = std::max(-1.0, std::min(1.0, CalcCosABUnclamped(E1, m1, E2, m2, s12)));
  out.cosTh_D0Bpi0 = std::max(-1.0, std::min(1.0, CalcCosABUnclamped(E3, m3, E2, m2, s23)));
  out.sin13 = std::sqrt(std::max(0.0, 1.0 - out.cosTh_D0D0B * out.cosTh_D0D0B));
  out.Delta_E = M - (E1 + E3);
  out.Delta_m = M - std::sqrt(s13);
  out.cosHel_D0pi0 = (out.s23_hi > out.s23_lo)
                         ? std::max(-1.0, std::min(1.0, 1.0 - 2.0 * (s23 - out.s23_lo) / (out.s23_hi - out.s23_lo)))
                         : 0.0;
  return true;
}

void BuildCanonicalFourMomenta(
    const DalitzKinematics& kin,
    EvtVector4R& p4_D0, EvtVector4R& p4_pi0, EvtVector4R& p4_D0B)
{
  const double px1 = kin.p1 * kin.sin13;
  const double pz1 = kin.p1 * kin.cosTh_D0D0B;
  p4_D0.set(kin.E1, px1, 0.0, pz1);
  p4_pi0.set(kin.E2, -px1, 0.0, -(pz1 + kin.p3));
  p4_D0B.set(kin.E3, 0.0, 0.0, kin.p3);
}

// Distribute weight uniformly across [v_lo, v_hi] so projected 1D curves remain
// smooth and weight-conserving without 2D-to-1D discrete-slice aliasing.
void FillBox1D(TH1D* h, double v_lo, double v_hi, double w)
{
  if (!(v_hi > v_lo)) {
    h->Fill(0.5 * (v_lo + v_hi), w);
    return;
  }

  TAxis* ax = h->GetXaxis();
  const int nb = ax->GetNbins();
  const double xmin = ax->GetXmin();
  const double xmax = ax->GetXmax();
  const double bw = (xmax - xmin) / nb;

  const int b0 = std::max(1, std::min(nb, static_cast<int>(std::floor((v_lo - xmin) / bw)) + 1));
  const int b1 = std::max(1, std::min(nb, static_cast<int>(std::floor((v_hi - xmin) / bw)) + 1));
  if (b0 == b1 && v_lo >= xmin && v_hi <= xmax) {
    h->AddBinContent(b0, w);
    return;
  }

  const double totalLen = v_hi - v_lo;
  if (v_lo < xmin) {
    h->AddBinContent(0, w * ((std::min(v_hi, xmin) - v_lo) / totalLen));
  }
  if (v_hi > xmax) {
    h->AddBinContent(nb + 1, w * ((v_hi - std::max(v_lo, xmax)) / totalLen));
  }

  const double c_lo = std::max(v_lo, xmin);
  const double c_hi = std::min(v_hi, xmax);
  if (c_hi <= c_lo) return;

  for (int b = b0; b <= b1; ++b) {
    const double blo = xmin + (b - 1) * bw;
    const double bhi = (b == nb) ? xmax : (xmin + b * bw);
    const double ov = std::min(c_hi, bhi) - std::max(c_lo, blo);
    if (ov > 0.0) {
      h->AddBinContent(b, w * (ov / totalLen));
    }
  }
}

// Map momentum bins back to s(p) = M^2 + m^2 - 2*M*sqrt(m^2 + p^2) so
// p_D0 and p_D0B remain exact near threshold (where dp/ds diverges as 1/p).
void FillMomentumBox1D(
    TH1D* h, double s_lo, double s_hi, double M, double m_part, double w)
{
  const double M2pm2 = M * M + m_part * m_part;
  const double twoM = 2.0 * M;
  auto calcP = [&](double sVal) {
    const double E = (M2pm2 - sVal) / twoM;
    return std::sqrt(std::max(0.0, E * E - m_part * m_part));
  };

  if (!(s_hi > s_lo)) {
    h->Fill(calcP(0.5 * (s_lo + s_hi)), w);
    return;
  }

  const double p_lo = calcP(s_hi);
  const double p_hi = calcP(s_lo);
  TAxis* ax = h->GetXaxis();
  const int nb = ax->GetNbins();
  const double xmin = ax->GetXmin();
  const double xmax = ax->GetXmax();
  const double bw = (xmax - xmin) / nb;

  const int b0 = std::max(1, std::min(nb, static_cast<int>(std::floor((p_lo - xmin) / bw)) + 1));
  const int b1 = std::max(1, std::min(nb, static_cast<int>(std::floor((p_hi - xmin) / bw)) + 1));
  if (b0 == b1 && p_lo >= xmin && p_hi <= xmax) {
    h->AddBinContent(b0, w);
    return;
  }

  const double totalLen = s_hi - s_lo;
  if (p_lo < xmin) {
    const double s_xmin = M2pm2 - twoM * std::hypot(m_part, xmin);
    if (s_hi > s_xmin) h->AddBinContent(0, w * ((s_hi - std::max(s_lo, s_xmin)) / totalLen));
  }
  if (p_hi > xmax) {
    const double s_xmax = M2pm2 - twoM * std::hypot(m_part, xmax);
    if (s_xmax > s_lo) h->AddBinContent(nb + 1, w * ((std::min(s_hi, s_xmax) - s_lo) / totalLen));
  }

  for (int b = b0; b <= b1; ++b) {
    const double blo = xmin + (b - 1) * bw;
    const double bhi = (b == nb) ? xmax : (xmin + b * bw);
    const double s_b_lo = M2pm2 - twoM * std::hypot(m_part, bhi);
    const double s_b_hi = M2pm2 - twoM * std::hypot(m_part, blo);
    const double ov = std::min(s_hi, s_b_hi) - std::max(s_lo, s_b_lo);
    if (ov > 0.0) {
      h->AddBinContent(b, w * (ov / totalLen));
    }
  }
}

// Build N+1 monotonically increasing grid edges over [s_min, s_max] spaced uniformly in
// a 50% Cauchy + 50% flat CDF blend so narrow D*0/anti-D*0 bands and the non-resonant
// continuum are both densely sampled without Cartesian grid-step aliasing.
std::vector<double> BuildCauchyFlatGrid(
    double s_min, double s_max, double m_res, double gamma_res, int N)
{
  std::vector<double> edges(N + 1);
  edges[0] = s_min;
  edges[N] = s_max;
  if (N <= 1 || !(s_max > s_min)) return edges;

  const double s0 = m_res * m_res;
  const double gamma_s = (m_res > 0.0 && gamma_res > 0.0) ? (m_res * gamma_res) : 0.0;
  const double atan_min = (gamma_s > 0.0) ? std::atan((s_min - s0) / gamma_s) : 0.0;
  const double atan_max = (gamma_s > 0.0) ? std::atan((s_max - s0) / gamma_s) : 0.0;
  const double atan_span = atan_max - atan_min;

  if (!(gamma_s > 0.0) || !(atan_span > 0.0)) {
    const double ds = (s_max - s_min) / N;
    for (int i = 1; i < N; ++i) edges[i] = s_min + i * ds;
    return edges;
  }

  const double s_span = s_max - s_min;
  auto cdf = [&](double s) {
    const double u_cauchy = (std::atan((s - s0) / gamma_s) - atan_min) / atan_span;
    const double u_flat = (s - s_min) / s_span;
    return 0.5 * (u_cauchy + u_flat);
  };

  for (int i = 1; i < N; ++i) {
    const double target = static_cast<double>(i) / N;
    double lo = edges[i - 1];
    double hi = s_max;
    for (int it = 0; it < 60; ++it) {
      const double mid = 0.5 * (lo + hi);
      if (cdf(mid) < target) {
        lo = mid;
      } else {
        hi = mid;
      }
    }
    edges[i] = 0.5 * (lo + hi);
  }
  return edges;
}

double ComputeMinDecayThreshold(const EvtId& parentId)
{
  const EvtId idDst0     = EvtPDL::getId("D*0");
  const EvtId idAntiDst0 = EvtPDL::getId("anti-D*0");

  auto minDaughterMass = [&](const EvtId& daugId) -> double {
    if (daugId == idDst0 || daugId == idAntiDst0) {
      const int ipar = daugId.getAlias();
      const int nModes = EvtDecayTable::getInstance()->getNMode(ipar);
      double minModeSum = 1.0e9;
      for (int im = 0; im < nModes; ++im) {
        EvtDecayBase* dec = EvtDecayTable::getInstance()->getDecay(ipar, im);
        if (!dec) continue;
        double sum = 0.0;
        for (int k = 0; k < dec->getNDaug(); ++k) {
          sum += EvtPDL::getMeanMass(dec->getDaug(k));
        }
        minModeSum = std::min(minModeSum, sum);
      }
      if (minModeSum < 1.0e8) return minModeSum;
    }
    return EvtPDL::getMeanMass(daugId);
  };

  const int ipar = parentId.getAlias();
  const int nModes = EvtDecayTable::getInstance()->getNMode(ipar);
  double minThresh = 1.0e9;
  for (int im = 0; im < nModes; ++im) {
    EvtDecayBase* dec = EvtDecayTable::getInstance()->getDecay(ipar, im);
    if (!dec) continue;
    double sum = 0.0;
    for (int k = 0; k < dec->getNDaug(); ++k) {
      sum += minDaughterMass(dec->getDaug(k));
    }
    minThresh = std::min(minThresh, sum);
  }
  return (minThresh < 1.0e8) ? (minThresh + 1.0e-5) : 0.0; // +10 keV to clear pi0 width
}

template <typename Func>
void FillAnalytic1D(TH1D* h, Func density, long nEntries)
{
  // 4-point Gauss-Legendre nodes and weights on [-1, 1]
  static const double kNodes[4] = {
      -0.8611363115940526, -0.3399810435848563,
       0.3399810435848563,  0.8611363115940526};
  static const double kWeights[4] = {
      0.3478548451374538, 0.6521451548625461,
      0.6521451548625461, 0.3478548451374538};

  TAxis* ax = h->GetXaxis();
  const int nb = ax->GetNbins();
  for (int b = 1; b <= nb; ++b) {
    const double lo = ax->GetBinLowEdge(b);
    const double hi = ax->GetBinUpEdge(b);
    const double mid = 0.5 * (lo + hi);
    const double half = 0.5 * (hi - lo);
    double integral = 0.0;
    for (int k = 0; k < 4; ++k) {
      integral += kWeights[k] * density(mid + half * kNodes[k]);
    }
    h->SetBinContent(b, half * integral);
  }
  h->ResetStats();
  if (nEntries > 0) h->SetEntries(static_cast<Double_t>(nEntries));
}

} // namespace

int main()
{
  // Set true to draw and write XtoD0Dbar0pi0_*.pdf directly from this executable;
  // disabled by default since makeXtoD0Dbar0pi0plots.C handles plotting from XtoD0Dbar0pi0.root.
  const bool make_pdf_plots = false;

  // Set true to sample X_1(3872) mass per event from EvtPDL::getMass(theId) (using its evt.pdl width)
  // instead of fixed nominal mass. Note: h_ModelPDF_* and X_ModelPDF assume fixed nominal mass and
  // are automatically skipped when use_variable_X_mass == true.
  const bool use_variable_X_mass = false;

  // Deterministic, noise-free Model-PDF histograms (evaluated on a 2D sub-grid in Dalitz space)
  const bool make_model_hists = true;
  const int model_dalitz_bins = 600;     // 600x600 high-resolution 2D Dalitz grid
  const int model_dalitz_subgrid = 3;    // 3x3 sub-bin averaging per 2D bin

  // Optional weighted flat-phase-space TTree ("X_ModelPDF") with full 5D kinematics + modelWeight
  const bool make_model_tree = false;
  const unsigned int nevents_model_tree = 640000;

  // Define the random number generator
  EvtRandomEngine* myRandomEngine = 0;

#ifdef EVTGEN_CPP11
  // Use the Mersenne-Twister generator (C++11 only)
  myRandomEngine = new EvtMTRandomEngine();
  std::cout << "C++11 detected. Mersenne-Twister generator now activated. " << std::endl;
#else
  myRandomEngine = new EvtSimpleRandomEngine();
#endif

  EvtRandom::setRandomEngine(myRandomEngine);

  EvtGen myGenerator("XtoD0Dbar0pi0.dec", "/Users/pnaik/work/EvtGen/EvtGen/evtgen/evt.pdl",
		     myRandomEngine);

  // Relevant lines in my evt.pdl ... you may wish to change these parameters in your evt.pdl
  // width from PDG
  // add  p Particle  X_1(3872)                    9920443  3.8716900e+00  1.2000000e-03  0.0000000e+00     0     2  0.0000000e+00    9920443
  // width from Voloshin 2003 paper
  // add  p Particle  anti-D*0                        -423  2.0068500e+00  4.3000000e-05  0.0000000e+00     0     2  0.0000000e+00       -423
  // add  p Particle  D*0                              423  2.0068500e+00  4.3000000e-05  0.0000000e+00     0     2  0.0000000e+00        423

  // Set up the parent particle [decay via Model]
  const EvtId theId = EvtPDL::getId("X_1(3872)");
  const double mass = EvtPDL::getMeanMass(theId);
  const EvtVector4R pInit(mass, 0.0, 0.0, 0.0); // Nominal mass (used when use_variable_X_mass == false)
  const double m_thresh_X = ComputeMinDecayThreshold(theId);
  std::cout << "theID: " << theId << "   " << "mass: " << mass << "   " << "m_thresh_X: " << m_thresh_X << std::endl;

  // Set up the parent particle [decay to PHSP only, for projections]
  // NOTE: X_PHSP (using myX_1(3872) below) is probably deprecated; kept intact for backward
  // compatibility. Use the deterministic h_ModelPDF_* histograms (or optional X_ModelPDF tree)
  // for exact X_D0D0BPI0 model projections.
  const EvtId theId_PHSP = EvtPDL::getId("myX_1(3872)"); // Paras made this clone particle and put it into evt.pdl
  const double mass_PHSP = EvtPDL::getMeanMass(theId_PHSP);
  std::cout << "theID_PHSP: " << theId_PHSP << "   " << "mass_PHSP: " << mass_PHSP << std::endl;
  //  const EvtVector4R pInit(EvtPDL::getMass(theId), 0.0, 0.0, 0.0); // Generates a mass according to a simple non-relativistic Breit-Wigner shape.
  const EvtVector4R pInit_PHSP(mass_PHSP, 0.0, 0.0, 0.0); // Returns the nominal mass.

  TFile* const rootfile = new TFile("XtoD0Dbar0pi0.root", "RECREATE");
  TTree* const roottree = new TTree("XtoD0Dbar0pi0", "");
  TTree* const roottree2 = new TTree("X_PHSP", "");

  double s_D0pi0, s_D0Bpi0, s_D0D0B;
  double s_D0pi0_2, s_D0Bpi0_2, s_D0D0B_2; // for "PHSP" part
  double CosTh_D0D0B, CosTh_D0pi0, CosTh_D0Bpi0;
  double pmag_D0, pmag_pi0, pmag_D0B;
  int matchCode;
  double weight;

  double px_X, py_X, pz_X, E_X;
  double px_D0, py_D0, pz_D0, E_D0;
  double px_pi0, py_pi0, pz_pi0, E_pi0;
  double px_D0B, py_D0B, pz_D0B, E_D0B;
  double Delta_E; // = m_X - (E_D0 + E_D0B)  in the X rest frame, so effectively E_pi0
  double Delta_m; // = m_X - m_D0D0B

  roottree->Branch("px_X", &px_X);
  roottree->Branch("py_X", &py_X);
  roottree->Branch("pz_X", &pz_X);
  roottree->Branch("E_X",  &E_X);

  roottree->Branch("px_D0", &px_D0);
  roottree->Branch("py_D0", &py_D0);
  roottree->Branch("pz_D0", &pz_D0);
  roottree->Branch("E_D0",  &E_D0);

  roottree->Branch("px_pi0", &px_pi0);
  roottree->Branch("py_pi0", &py_pi0);
  roottree->Branch("pz_pi0", &pz_pi0);
  roottree->Branch("E_pi0",  &E_pi0);

  roottree->Branch("px_D0B", &px_D0B);
  roottree->Branch("py_D0B", &py_D0B);
  roottree->Branch("pz_D0B", &pz_D0B);
  roottree->Branch("E_D0B",  &E_D0B);

  roottree->Branch("pmag_D0", &pmag_D0);
  roottree->Branch("pmag_pi0", &pmag_pi0);
  roottree->Branch("pmag_D0B", &pmag_D0B);

  roottree->Branch("s_D0pi0", &s_D0pi0);
  roottree->Branch("s_D0Bpi0", &s_D0Bpi0);
  roottree->Branch("s_D0D0B", &s_D0D0B);

  roottree->Branch("CosTh_D0D0B", &CosTh_D0D0B);
  roottree->Branch("CosTh_D0pi0", &CosTh_D0pi0);
  roottree->Branch("CosTh_D0Bpi0", &CosTh_D0Bpi0);

  roottree->Branch("Delta_E",&Delta_E);
  roottree->Branch("Delta_m",&Delta_m);

  roottree->Branch("matchCode", &matchCode);

  roottree2->Branch("s_D0pi0_PHSP", &s_D0pi0_2);
  roottree2->Branch("s_D0Bpi0_PHSP", &s_D0Bpi0_2);
  roottree2->Branch("s_D0D0B_PHSP", &s_D0D0B_2);

  roottree2->Branch("weight", &weight);

  int m=5;
  TH1** h_DalitzPlot = new TH1*[m];
  TH1** h_DalitzPlotE = new TH1*[m];
  TH1** h_DalitzPlot2 = new TH1*[m];
  TH1** h_cosangleD0D0B = new TH1*[m];
  TH1** h_cosangleD0pi0 = new TH1*[m];
  TH1** h_cosangleD0Bpi0 = new TH1*[m];
  TH1** h_pmag_D0 = new TH1*[m];
  TH1** h_pmag_D0B = new TH1*[m];
  TH1** h_pmag_pi0 = new TH1*[m];

  // Generate the events [PHSP]
  // NOTE: X_PHSP is probably deprecated; kept intact for backward compatibility.

  clock_t tStart_PHSP = clock();
  const unsigned int nevents_PHSP = 16000;
  for( unsigned int i=0; i<nevents_PHSP; ++i )
  {
	EvtParticle* const baseParticle_PHSP = EvtParticleFactory::particleFactory(theId_PHSP, pInit_PHSP);
	myGenerator.generateDecay(baseParticle_PHSP);
    EvtVector4R p_D0_PHSP;
    EvtVector4R p_pi0_PHSP;
    EvtVector4R p_D0B_PHSP;
    p_D0_PHSP  = baseParticle_PHSP->getDaug(0)->getP4Lab();
    p_pi0_PHSP = baseParticle_PHSP->getDaug(1)->getP4Lab();
    p_D0B_PHSP = baseParticle_PHSP->getDaug(2)->getP4Lab();
    double M_Dst0 = 2.00685;
    EvtComplex sqrt_of_minus_1(0,1);
    double Gamma_Dst0antiD0 = 0.0021;
    EvtComplex Amp = 1 / (M_Dst0*M_Dst0 - (p_pi0_PHSP+p_D0_PHSP).mass2() - sqrt_of_minus_1*M_Dst0*Gamma_Dst0antiD0);
    double Amp2 = abs2(Amp);
    s_D0pi0_2 = (p_pi0_PHSP+p_D0_PHSP).mass2();
    s_D0D0B_2 = (p_D0B_PHSP+p_D0_PHSP).mass2();
    s_D0Bpi0_2 = (p_pi0_PHSP+p_D0B_PHSP).mass2();
    weight = Amp2;
    roottree2->Fill();
    baseParticle_PHSP->deleteTree();
  }
  printf("Time taken to generate events: %.2fs\n", (double)(clock() - tStart_PHSP)/CLOCKS_PER_SEC);

  // Locate active EvtXtoD0D0Bpi0 model instance for deterministic Model-PDF / optional weighted tree
  EvtXtoD0D0Bpi0* activeXModel = nullptr;
  if (use_variable_X_mass) {
    if (make_model_hists || make_model_tree) {
      std::cout << "Note: use_variable_X_mass is true; skipping fixed-mass Model-PDF histograms "
                << "and X_ModelPDF tree." << std::endl;
    }
  } else {
    const int ipar_X = theId.getAlias();
    const int nModes_X = EvtDecayTable::getInstance()->getNMode(ipar_X);
    for (int imode = 0; imode < nModes_X; ++imode) {
      EvtDecayBase* dec = EvtDecayTable::getInstance()->getDecay(ipar_X, imode);
      activeXModel = dynamic_cast<EvtXtoD0D0Bpi0*>(dec);
      if (activeXModel) break;
    }
    if ((make_model_hists || make_model_tree) && !activeXModel) {
      std::cout << "Note: X_1(3872) is not configured with X_D0D0BPI0 in XtoD0Dbar0pi0.dec; "
                << "skipping Model-PDF histograms and X_ModelPDF tree." << std::endl;
    }
  }

  // Deterministic, noise-free Model-PDF 2D & 1D histograms
  if (make_model_hists && activeXModel) {
    clock_t tStart_model = clock();
    rootfile->cd();

    const double M  = mass;
    const double m1 = activeXModel->getMD0();
    const double m2 = activeXModel->getMpi0();
    const double m3 = activeXModel->getMantiD0();
    const double sumM2 = M * M + m1 * m1 + m2 * m2 + m3 * m3;

    const double w0 = activeXModel->getPol0();
    const double w1 = activeXModel->getPol1();
    const double w2 = activeXModel->getPol2();
    const double pol_avg = (w0 + w1 + w2) / 3.0;

    const EvtVector4C eps0(0.0, 1.0, 0.0, 0.0);
    const EvtVector4C eps1(0.0, 0.0, 1.0, 0.0);
    const EvtVector4C eps2(0.0, 0.0, 0.0, 1.0);

    const int nb = model_dalitz_bins;
    const int K = model_dalitz_subgrid;

    TH2D* const h_ModelPDF_Dalitz = new TH2D(
        "h_ModelPDF_Dalitz",
        "X(3872) #rightarrow D^{0} #bar{D^{0}} #pi^{0} (Model PDF);m^{2}_{D^{0}#pi^{0}} (GeV^{2}/c^{4});m^{2}_{#bar{D^{0}}#pi^{0}} (GeV^{2}/c^{4})",
        nb, 3.995, 4.035, nb, 3.995, 4.035);
    TH2D* const h_ModelPDF_Dalitz_Zoom = new TH2D(
        "h_ModelPDF_Dalitz_Zoom",
        "X(3872) #rightarrow D^{0} #bar{D^{0}} #pi^{0} (Model PDF);m^{2}_{D^{0}#pi^{0}} (GeV^{2}/c^{4});m^{2}_{#bar{D^{0}}#pi^{0}} (GeV^{2}/c^{4})",
        nb, 3.999, 4.0285, nb, 3.999, 4.0285);
    TH2D* const h_ModelPDF_DalitzE = new TH2D(
        "h_ModelPDF_DalitzE",
        "X(3872) #rightarrow D^{0} #bar{D^{0}} #pi^{0} (Model PDF);m^{2}_{D^{0}#pi^{0}} (GeV^{2}/c^{4});m^{2}_{#bar{D^{0}}#pi^{0}} (GeV^{2}/c^{4})",
        nb, 4.017, 4.032, nb, 4.017, 4.032);
    TH2D* const h_ModelPDF_Dalitz2 = new TH2D(
        "h_ModelPDF_Dalitz2",
        "X(3872) #rightarrow D^{0} #bar{D^{0}} #pi^{0} (Model PDF);m^{2}_{D^{0}#pi^{0}} (GeV^{2}/c^{4});m^{2}_{D^{0}#bar{D^{0}}} (GeV^{2}/c^{4})",
        nb, 3.995, 4.035, nb, 13.90, 13.97);

    TH1D* const h_ModelPDF_s_D0pi0         = new TH1D("h_ModelPDF_s_D0pi0",         "Model PDF: s_{D^{0}#pi^{0}};m^{2}_{D^{0}#pi^{0}} (GeV^{2}/c^{4});Density", 300, 3.999, 4.0285);
    TH1D* const h_ModelPDF_s_D0Bpi0        = new TH1D("h_ModelPDF_s_D0Bpi0",        "Model PDF: s_{#bar{D^{0}}#pi^{0}};m^{2}_{#bar{D^{0}}#pi^{0}} (GeV^{2}/c^{4});Density", 300, 3.999, 4.0285);
    TH1D* const h_ModelPDF_s_D0D0B         = new TH1D("h_ModelPDF_s_D0D0B",         "Model PDF: s_{D^{0}#bar{D^{0}}};m^{2}_{D^{0}#bar{D^{0}}} (GeV^{2}/c^{4});Density", 280, 13.90, 13.97);
    TH1D* const h_ModelPDF_CosTh_D0D0B     = new TH1D("h_ModelPDF_CosTh_D0D0B",     "Model PDF: cos#theta_{D^{0}#bar{D^{0}}};cos#theta_{D^{0}#bar{D^{0}}};Density", 220, -1.1, 1.1);
    TH1D* const h_ModelPDF_CosTh_D0pi0     = new TH1D("h_ModelPDF_CosTh_D0pi0",     "Model PDF: cos#theta_{D^{0}#pi^{0}};cos#theta_{D^{0}#pi^{0}};Density", 220, -1.1, 1.1);
    TH1D* const h_ModelPDF_CosTh_D0Bpi0    = new TH1D("h_ModelPDF_CosTh_D0Bpi0",    "Model PDF: cos#theta_{#bar{D^{0}}#pi^{0}};cos#theta_{#bar{D^{0}}#pi^{0}};Density", 220, -1.1, 1.1);
    TH1D* const h_ModelPDF_pmag_D0         = new TH1D("h_ModelPDF_pmag_D0",         "Model PDF: |p_{D^{0}}|;|p_{D^{0}}| (GeV/c);Density", 260, 0.0, 0.13);
    TH1D* const h_ModelPDF_pmag_D0B        = new TH1D("h_ModelPDF_pmag_D0B",        "Model PDF: |p_{#bar{D^{0}}}|;|p_{#bar{D^{0}}}| (GeV/c);Density", 260, 0.0, 0.13);
    TH1D* const h_ModelPDF_pmag_pi0        = new TH1D("h_ModelPDF_pmag_pi0",        "Model PDF: |p_{#pi^{0}}|;|p_{#pi^{0}}| (GeV/c);Density", 300, 0.0, 0.06);
    TH1D* const h_ModelPDF_Delta_E         = new TH1D("h_ModelPDF_Delta_E",         "Model PDF: #Delta E;m_{X} - (E_{D^{0}} + E_{#bar{D^{0}}}) (GeV);Density", 250, 0.134, 0.145);
    TH1D* const h_ModelPDF_Delta_m         = new TH1D("h_ModelPDF_Delta_m",         "Model PDF: #Delta m;m_{X} - m_{D^{0}#bar{D^{0}}} (GeV);Density", 250, 0.134, 0.145);
    TH1D* const h_ModelPDF_cosHel_D0pi0    = new TH1D("h_ModelPDF_cosHel_D0pi0",    "Model PDF: cos#theta_{hel}(D^{0} in D^{0}#pi^{0});cos#theta_{hel}(D^{0});Density", 200, -1.0, 1.0);
    TH1D* const h_ModelPDF_alpha           = new TH1D("h_ModelPDF_alpha",           "Model PDF: Euler #alpha (azimuth);#alpha (rad);Density", 200, 0.0, EvtConst::twoPi);
    TH1D* const h_ModelPDF_cosBeta         = new TH1D("h_ModelPDF_cosBeta",         "Model PDF: Euler cos#beta (cos#theta_{#bar{D^{0}}});cos#beta;Density", 200, -1.0, 1.0);
    TH1D* const h_ModelPDF_gamma           = new TH1D("h_ModelPDF_gamma",           "Model PDF: Euler #gamma (roll);#gamma (rad);Density", 200, 0.0, EvtConst::twoPi);
    TH1D* const h_ModelPDF_cosTheta_normal = new TH1D("h_ModelPDF_cosTheta_normal", "Model PDF: cos#theta_{normal} (n #propto p_{D^{0}} #times p_{#bar{D^{0}}});cos#theta_{n};Density", 200, -1.0, 1.0);

    auto evalModel2DGrid = [&](TH2D* h, long& nValidOut) {
      nValidOut = 0;

      const TAxis* xAx = h->GetXaxis();
      const TAxis* yAx = h->GetYaxis();
      const int nx = xAx->GetNbins();
      const int ny = yAx->GetNbins();
      const double xMin = xAx->GetXmin(), xMax = xAx->GetXmax();
      const double yMin = yAx->GetXmin(), yMax = yAx->GetXmax();
      const double dx = (xMax - xMin) / nx;
      const double dy = (yMax - yMin) / ny;
      const double ddx = dx / K;
      const double ddy = dy / K;
      const double dArea = ddx * ddy;
      const double s12_kin_min_grid = (m1 + m2) * (m1 + m2);
      const double s12_kin_max_grid = (M - m3) * (M - m3);

      for (int ix = 1; ix <= nx; ++ix) {
        const double x0 = xMin + (ix - 1) * dx;
        for (int kx = 0; kx < K; ++kx) {
          const double s12 = x0 + (kx + 0.5) * ddx;
          if (s12 <= s12_kin_min_grid || s12 >= s12_kin_max_grid) continue;

          double s23_lo_slice = 0.0, s23_hi_slice = 0.0;
          activeXModel->getDalitzLimits(s12, M, m1, m2, m3, s23_lo_slice, s23_hi_slice);
          if (s23_hi_slice <= s23_lo_slice) continue;

          const double yLowCut = std::max(yMin, s23_lo_slice);
          const double yHighCut = std::min(yMax, s23_hi_slice);
          if (yHighCut <= yLowCut) continue;

          const int iyStart = std::max(1, static_cast<int>(std::floor((yLowCut - yMin) / dy)) + 1);
          const int iyEnd   = std::min(ny, static_cast<int>(std::floor((yHighCut - yMin) / dy)) + 1);

          for (int iy = iyStart; iy <= iyEnd; ++iy) {
            const double y0 = yMin + (iy - 1) * dy;
            double binAdd = 0.0;
            for (int ky = 0; ky < K; ++ky) {
              const double s23 = y0 + (ky + 0.5) * ddy;
              DalitzKinematics kin;
              if (!ComputeDalitzKinematics(s12, s23, M, m1, m2, m3, activeXModel, kin)) continue;

              EvtVector4R p4_D0, p4_pi0, p4_D0B;
              BuildCanonicalFourMomenta(kin, p4_D0, p4_pi0, p4_D0B);

              EvtComplex a0(0.0, 0.0), a1(0.0, 0.0), a2(0.0, 0.0);
              activeXModel->computeAmplitudes(M, p4_D0, p4_pi0, p4_D0B, eps0, eps1, eps2, a0, a1, a2, true);

              const double a0_2 = abs2(a0);
              const double a2_2 = abs2(a2);
              const double a1_2 = abs2(a1);
              const double cellWeight = dArea * pol_avg * (a0_2 + a1_2 + a2_2);

              binAdd += cellWeight;
              nValidOut++;
            }
            if (binAdd > 0.0) {
              h->AddBinContent(h->GetBin(ix, iy), binAdd);
            }
          }
        }
      }
      h->ResetStats();
      if (nValidOut > 0) h->SetEntries(static_cast<Double_t>(nValidOut));
    };

    long nValid_Dalitz = 0, nValid_Zoom = 0, nValid_E = 0, nValid_Dalitz2 = 0;

    // 1) Full-range and zoomed Dalitz 2D PDFs on uniform Cartesian grids
    const double s12_kin_min = (m1 + m2) * (m1 + m2);
    const double s12_kin_max = (M - m3) * (M - m3);
    const double s23_kin_min = (m2 + m3) * (m2 + m3);
    const double s23_kin_max = (M - m1) * (M - m1);

    evalModel2DGrid(h_ModelPDF_Dalitz, nValid_Dalitz);
    evalModel2DGrid(h_ModelPDF_Dalitz_Zoom, nValid_Zoom);
    (void)nValid_Dalitz;
    (void)nValid_Zoom;

    // 1b) Boundary-fitted, diagonal-split Cauchy+flat quadrature for 1D internal marginals & I_xx/I_zz
    // Partitioning cleanly along s23 == s12 removes Cartesian boundary depletion near cos = +/-1
    // while keeping D*0 (s12) and anti-D*0 (s23) narrow ridges densely resolved.
    double I_xx = 0.0, I_zz = 0.0;
    long nValid_1D = 0;
    {
      const int N_s = 1600;
      const int N_y = 600;
      const EvtId idDst0 = EvtPDL::getId("D*0");
      const EvtId idAntiDst0 = EvtPDL::getId("anti-D*0");
      const double m_Dst0 = (idDst0.getId() >= 0) ? EvtPDL::getMeanMass(idDst0) : 2.00685;
      const double g_Dst0 = (idDst0.getId() >= 0) ? EvtPDL::getWidth(idDst0) : 0.0;
      const double m_antiDst0 = (idAntiDst0.getId() >= 0) ? EvtPDL::getMeanMass(idAntiDst0) : m_Dst0;
      const double g_antiDst0 = (idAntiDst0.getId() >= 0) ? EvtPDL::getWidth(idAntiDst0) : g_Dst0;

      const std::vector<double> s12_edges = BuildCauchyFlatGrid(s12_kin_min, s12_kin_max, m_Dst0, g_Dst0, N_s);
      const std::vector<double> s23_edges = BuildCauchyFlatGrid(s23_kin_min, s23_kin_max, m_antiDst0, g_antiDst0, N_s);

      auto eval1DPoint = [&](double s12_cell_lo, double s12_cell_hi, double s23_cell_lo, double s23_cell_hi) {
        const double s12 = 0.5 * (s12_cell_lo + s12_cell_hi);
        const double s23 = 0.5 * (s23_cell_lo + s23_cell_hi);
        const double dArea = (s12_cell_hi - s12_cell_lo) * (s23_cell_hi - s23_cell_lo);
        if (!(dArea > 0.0)) return;

        DalitzKinematics kin;
        if (!ComputeDalitzKinematics(s12, s23, M, m1, m2, m3, activeXModel, kin)) return;

        EvtVector4R p4_D0, p4_pi0, p4_D0B;
        BuildCanonicalFourMomenta(kin, p4_D0, p4_pi0, p4_D0B);

        EvtComplex a0(0.0, 0.0), a1(0.0, 0.0), a2(0.0, 0.0);
        activeXModel->computeAmplitudes(M, p4_D0, p4_pi0, p4_D0B, eps0, eps1, eps2, a0, a1, a2, true);

        const double a0_2 = abs2(a0);
        const double a1_2 = abs2(a1);
        const double a2_2 = abs2(a2);
        const double cellWeight = dArea * pol_avg * (a0_2 + a1_2 + a2_2);

        I_xx += dArea * a0_2;
        I_zz += dArea * a2_2;
        nValid_1D++;

        // Exact cell-interval distribution eliminates outer-slice moire on single-coordinate observables
        FillBox1D(h_ModelPDF_s_D0pi0, s12_cell_lo, s12_cell_hi, cellWeight);
        FillBox1D(h_ModelPDF_s_D0Bpi0, s23_cell_lo, s23_cell_hi, cellWeight);
        FillMomentumBox1D(h_ModelPDF_pmag_D0, s23_cell_lo, s23_cell_hi, M, m1, cellWeight);
        FillMomentumBox1D(h_ModelPDF_pmag_D0B, s12_cell_lo, s12_cell_hi, M, m3, cellWeight);

        h_ModelPDF_s_D0D0B->Fill(kin.s13, cellWeight);
        h_ModelPDF_CosTh_D0D0B->Fill(kin.cosTh_D0D0B, cellWeight);
        h_ModelPDF_CosTh_D0pi0->Fill(kin.cosTh_D0pi0, cellWeight);
        h_ModelPDF_CosTh_D0Bpi0->Fill(kin.cosTh_D0Bpi0, cellWeight);
        h_ModelPDF_pmag_pi0->Fill(kin.p2, cellWeight);
        h_ModelPDF_Delta_E->Fill(kin.Delta_E, cellWeight);
        h_ModelPDF_Delta_m->Fill(kin.Delta_m, cellWeight);
        h_ModelPDF_cosHel_D0pi0->Fill(kin.cosHel_D0pi0, cellWeight);
      };

      // Half 1: s23 <= s12 (resolves D*0 resonance along s12 and exact Dalitz boundary)
      for (int i = 0; i < N_s; ++i) {
        if (!(s12_edges[i + 1] > s12_edges[i])) continue;
        const double s12 = 0.5 * (s12_edges[i] + s12_edges[i + 1]);

        double s23_lo = 0.0, s23_hi = 0.0;
        activeXModel->getDalitzLimits(s12, M, m1, m2, m3, s23_lo, s23_hi);
        const double y_hi = std::min(s23_hi, s12);
        if (!(y_hi > s23_lo)) continue;

        const double dy = (y_hi - s23_lo) / N_y;
        for (int j = 0; j < N_y; ++j) {
          eval1DPoint(s12_edges[i], s12_edges[i + 1],
                      s23_lo + j * dy, (j + 1 == N_y) ? y_hi : (s23_lo + (j + 1) * dy));
        }
      }

      // Half 2: s12 < s23 (resolves anti-D*0 resonance along s23 and exact Dalitz boundary)
      for (int i = 0; i < N_s; ++i) {
        if (!(s23_edges[i + 1] > s23_edges[i])) continue;
        const double s23 = 0.5 * (s23_edges[i] + s23_edges[i + 1]);

        double s12_lo = 0.0, s12_hi = 0.0;
        activeXModel->getDalitzLimits(s23, M, m3, m2, m1, s12_lo, s12_hi);
        const double x_hi = std::min(s12_hi, s23);
        if (!(x_hi > s12_lo)) continue;

        const double dx = (x_hi - s12_lo) / N_y;
        for (int j = 0; j < N_y; ++j) {
          eval1DPoint(s12_lo + j * dx, (j + 1 == N_y) ? x_hi : (s12_lo + (j + 1) * dx),
                      s23_edges[i], s23_edges[i + 1]);
        }
      }
    }

    for (TH1D* h1d : {
             h_ModelPDF_s_D0pi0, h_ModelPDF_s_D0Bpi0, h_ModelPDF_s_D0D0B,
             h_ModelPDF_CosTh_D0D0B, h_ModelPDF_CosTh_D0pi0, h_ModelPDF_CosTh_D0Bpi0,
             h_ModelPDF_pmag_D0, h_ModelPDF_pmag_D0B, h_ModelPDF_pmag_pi0,
             h_ModelPDF_Delta_E, h_ModelPDF_Delta_m, h_ModelPDF_cosHel_D0pi0}) {
      h1d->ResetStats();
      if (nValid_1D > 0) h1d->SetEntries(static_cast<Double_t>(nValid_1D));
    }

    // 2) Closed-form 1D marginal PDFs for the 3 Euler angles & decay-plane normal
    const double inv2Pi = 1.0 / EvtConst::twoPi;
    const double wT = 0.5 * (w0 + w1);
    FillAnalytic1D(h_ModelPDF_alpha, [&](double alpha) {
      const double c = std::cos(alpha);
      const double s = std::sin(alpha);
      const double c2 = c * c;
      const double s2 = s * s;
      const double c_xx = w0 * (c2 / 6.0 + 0.5 * s2) + w1 * (0.5 * c2 + s2 / 6.0) + w2 / 3.0;
      const double c_zz = (2.0 / 3.0) * (w0 * c2 + w1 * s2) + w2 / 3.0;
      return inv2Pi * (c_xx * I_xx + c_zz * I_zz);
    }, nValid_1D);

    FillAnalytic1D(h_ModelPDF_cosBeta, [&](double c) {
      const double c2 = c * c;
      const double c_xx = 0.5 * wT * (1.0 + c2) + 0.5 * w2 * (1.0 - c2);
      const double c_zz = wT * (1.0 - c2) + w2 * c2;
      return 0.5 * (c_xx * I_xx + c_zz * I_zz);
    }, nValid_1D);

    FillAnalytic1D(h_ModelPDF_gamma, [&](double gamma) {
      const double c = std::cos(gamma);
      const double s = std::sin(gamma);
      const double c2 = c * c;
      const double s2 = s * s;
      const double c_xx = (w0 + w1) * (c2 / 6.0 + 0.5 * s2) + (2.0 / 3.0) * w2 * c2;
      const double c_zz = pol_avg;
      return inv2Pi * (c_xx * I_xx + c_zz * I_zz);
    }, nValid_1D);

    FillAnalytic1D(h_ModelPDF_cosTheta_normal, [&](double cn) {
      const double cn2 = cn * cn;
      return 0.5 * (0.25 * (w0 + w1) * (1.0 + cn2) + 0.5 * w2 * (1.0 - cn2)) * (I_xx + I_zz);
    }, nValid_1D);

    // 4) High-resolution peak intersection DalitzE 2D PDF
    evalModel2DGrid(h_ModelPDF_DalitzE, nValid_E);
    (void)nValid_E;

    // 5) Direct (s_D0pi0, s_D0D0B) Dalitz2 2D PDF (unit Jacobian: s23 = sumM2 - s12 - s13)
    {
      const TAxis* xAx = h_ModelPDF_Dalitz2->GetXaxis();
      const TAxis* yAx = h_ModelPDF_Dalitz2->GetYaxis();
      const int nx = xAx->GetNbins(), ny = yAx->GetNbins();
      const double xMin = xAx->GetXmin(), xMax = xAx->GetXmax();
      const double yMin = yAx->GetXmin(), yMax = yAx->GetXmax();
      const double dx = (xMax - xMin) / nx, dy = (yMax - yMin) / ny;
      const double ddx = dx / K, ddy = dy / K;
      const double dArea = ddx * ddy;

      for (int ix = 1; ix <= nx; ++ix) {
        const double x0 = xMin + (ix - 1) * dx;
        for (int kx = 0; kx < K; ++kx) {
          const double s12 = x0 + (kx + 0.5) * ddx;
          if (s12 <= s12_kin_min || s12 >= s12_kin_max) continue;

          double s23_lo = 0.0, s23_hi = 0.0;
          activeXModel->getDalitzLimits(s12, M, m1, m2, m3, s23_lo, s23_hi);
          if (s23_hi <= s23_lo) continue;

          const double s13_lo_slice = sumM2 - s12 - s23_hi;
          const double s13_hi_slice = sumM2 - s12 - s23_lo;
          const double yLowCut = std::max(yMin, s13_lo_slice);
          const double yHighCut = std::min(yMax, s13_hi_slice);
          if (yHighCut <= yLowCut) continue;

          const int iyStart = std::max(1, static_cast<int>(std::floor((yLowCut - yMin) / dy)) + 1);
          const int iyEnd   = std::min(ny, static_cast<int>(std::floor((yHighCut - yMin) / dy)) + 1);

          for (int iy = iyStart; iy <= iyEnd; ++iy) {
            const double y0 = yMin + (iy - 1) * dy;
            double binAdd = 0.0;
            for (int ky = 0; ky < K; ++ky) {
              const double s13 = y0 + (ky + 0.5) * ddy;
              const double s23 = sumM2 - s12 - s13;
              DalitzKinematics kin;
              if (!ComputeDalitzKinematics(s12, s23, M, m1, m2, m3, activeXModel, kin)) continue;

              EvtVector4R p4_D0, p4_pi0, p4_D0B;
              BuildCanonicalFourMomenta(kin, p4_D0, p4_pi0, p4_D0B);

              EvtComplex a0(0.0, 0.0), a1(0.0, 0.0), a2(0.0, 0.0);
              activeXModel->computeAmplitudes(M, p4_D0, p4_pi0, p4_D0B, eps0, eps1, eps2, a0, a1, a2, true);
              binAdd += dArea * pol_avg * (abs2(a0) + abs2(a1) + abs2(a2));
              nValid_Dalitz2++;
            }
            if (binAdd > 0.0) {
              h_ModelPDF_Dalitz2->AddBinContent(h_ModelPDF_Dalitz2->GetBin(ix, iy), binAdd);
            }
          }
        }
      }
      h_ModelPDF_Dalitz2->ResetStats();
      if (nValid_Dalitz2 > 0) h_ModelPDF_Dalitz2->SetEntries(static_cast<Double_t>(nValid_Dalitz2));
    }

    printf("Time taken to evaluate deterministic Model-PDF histograms (%dx%d, %dx%d subgrid): %.2fs\n",
           nb, nb, K, K, (double)(clock() - tStart_model) / CLOCKS_PER_SEC);
  }

  // Optional 5D weighted flat-phase-space TTree ("X_ModelPDF"), off by default
  if (make_model_tree && activeXModel) {
    clock_t tStart_mtree = clock();
    rootfile->cd();
    TTree* const roottree_model = new TTree("X_ModelPDF", "");

    double m_px_D0, m_py_D0, m_pz_D0, m_E_D0;
    double m_px_pi0, m_py_pi0, m_pz_pi0, m_E_pi0;
    double m_px_D0B, m_py_D0B, m_pz_D0B, m_E_D0B;
    double m_pmag_D0, m_pmag_pi0, m_pmag_D0B;
    double m_s_D0pi0, m_s_D0Bpi0, m_s_D0D0B;
    double m_CosTh_D0D0B, m_CosTh_D0pi0, m_CosTh_D0Bpi0;
    double m_Delta_E, m_Delta_m;
    double m_cosHel_D0pi0, m_alpha, m_cosBeta, m_gamma, m_cosTheta_normal;
    double m_modelWeight;

    roottree_model->Branch("px_D0",  &m_px_D0);
    roottree_model->Branch("py_D0",  &m_py_D0);
    roottree_model->Branch("pz_D0",  &m_pz_D0);
    roottree_model->Branch("E_D0",   &m_E_D0);
    roottree_model->Branch("px_pi0", &m_px_pi0);
    roottree_model->Branch("py_pi0", &m_py_pi0);
    roottree_model->Branch("pz_pi0", &m_pz_pi0);
    roottree_model->Branch("E_pi0",  &m_E_pi0);
    roottree_model->Branch("px_D0B", &m_px_D0B);
    roottree_model->Branch("py_D0B", &m_py_D0B);
    roottree_model->Branch("pz_D0B", &m_pz_D0B);
    roottree_model->Branch("E_D0B",  &m_E_D0B);
    roottree_model->Branch("pmag_D0",  &m_pmag_D0);
    roottree_model->Branch("pmag_pi0", &m_pmag_pi0);
    roottree_model->Branch("pmag_D0B", &m_pmag_D0B);
    roottree_model->Branch("s_D0pi0",  &m_s_D0pi0);
    roottree_model->Branch("s_D0Bpi0", &m_s_D0Bpi0);
    roottree_model->Branch("s_D0D0B",  &m_s_D0D0B);
    roottree_model->Branch("CosTh_D0D0B",  &m_CosTh_D0D0B);
    roottree_model->Branch("CosTh_D0pi0",  &m_CosTh_D0pi0);
    roottree_model->Branch("CosTh_D0Bpi0", &m_CosTh_D0Bpi0);
    roottree_model->Branch("Delta_E", &m_Delta_E);
    roottree_model->Branch("Delta_m", &m_Delta_m);
    roottree_model->Branch("cosHel_D0pi0",    &m_cosHel_D0pi0);
    roottree_model->Branch("alpha",           &m_alpha);
    roottree_model->Branch("cosBeta",         &m_cosBeta);
    roottree_model->Branch("gamma",           &m_gamma);
    roottree_model->Branch("cosTheta_normal", &m_cosTheta_normal);
    roottree_model->Branch("modelWeight",     &m_modelWeight);

    const double M  = mass;
    const double m1 = activeXModel->getMD0();
    const double m2 = activeXModel->getMpi0();
    const double m3 = activeXModel->getMantiD0();
    const double s12_min = (m1 + m2) * (m1 + m2);
    const double s12_max = (M - m3) * (M - m3);
    const double s23_min = (m2 + m3) * (m2 + m3);
    const double s23_max = (M - m1) * (M - m1);
    const double w0 = activeXModel->getPol0();
    const double w1 = activeXModel->getPol1();
    const double w2 = activeXModel->getPol2();
    const EvtVector4C eps0(0.0, 1.0, 0.0, 0.0);
    const EvtVector4C eps1(0.0, 0.0, 1.0, 0.0);
    const EvtVector4C eps2(0.0, 0.0, 0.0, 1.0);

    for (unsigned int i = 0; i < nevents_model_tree; ++i) {
      if (nevents_model_tree >= 10 && (i % (nevents_model_tree / 10) == 0)) {
        std::cout << i << " of " << nevents_model_tree << " X_ModelPDF events sampled" << std::endl;
      }

      DalitzKinematics kin;
      while (!kin.valid) {
        const double trial_s12 = EvtRandom::Flat(s12_min, s12_max);
        const double trial_s23 = EvtRandom::Flat(s23_min, s23_max);
        ComputeDalitzKinematics(trial_s12, trial_s23, M, m1, m2, m3, activeXModel, kin);
      }

      EvtVector4R p4_D0, p4_pi0, p4_D0B;
      BuildCanonicalFourMomenta(kin, p4_D0, p4_pi0, p4_D0B);

      m_alpha   = EvtRandom::Flat(EvtConst::twoPi);
      m_cosBeta = EvtRandom::Flat(-1.0, 1.0);
      m_gamma   = EvtRandom::Flat(EvtConst::twoPi);
      const double beta = std::acos(m_cosBeta);
      p4_D0.applyRotateEuler(m_alpha, beta, m_gamma);
      p4_pi0.applyRotateEuler(m_alpha, beta, m_gamma);
      p4_D0B.applyRotateEuler(m_alpha, beta, m_gamma);

      EvtComplex a0(0.0, 0.0), a1(0.0, 0.0), a2(0.0, 0.0);
      activeXModel->computeAmplitudes(M, p4_D0, p4_pi0, p4_D0B, eps0, eps1, eps2, a0, a1, a2, true);
      m_modelWeight = w0 * abs2(a0) + w1 * abs2(a1) + w2 * abs2(a2);

      m_px_D0  = p4_D0.get(1);  m_py_D0  = p4_D0.get(2);  m_pz_D0  = p4_D0.get(3);  m_E_D0  = p4_D0.get(0);
      m_px_pi0 = p4_pi0.get(1); m_py_pi0 = p4_pi0.get(2); m_pz_pi0 = p4_pi0.get(3); m_E_pi0 = p4_pi0.get(0);
      m_px_D0B = p4_D0B.get(1); m_py_D0B = p4_D0B.get(2); m_pz_D0B = p4_D0B.get(3); m_E_D0B = p4_D0B.get(0);

      m_pmag_D0  = kin.p1;
      m_pmag_pi0 = kin.p2;
      m_pmag_D0B = kin.p3;
      m_s_D0pi0  = kin.s12;
      m_s_D0Bpi0 = kin.s23;
      m_s_D0D0B  = kin.s13;
      m_CosTh_D0D0B  = kin.cosTh_D0D0B;
      m_CosTh_D0pi0  = kin.cosTh_D0pi0;
      m_CosTh_D0Bpi0 = kin.cosTh_D0Bpi0;
      m_Delta_E      = kin.Delta_E;
      m_Delta_m      = kin.Delta_m;
      m_cosHel_D0pi0 = kin.cosHel_D0pi0;

      const EvtVector4R n_vec = p4_D0.cross(p4_D0B);
      const double n_mag = n_vec.d3mag();
      m_cosTheta_normal = (n_mag > 0.0) ? (n_vec.get(3) / n_mag) : 0.0;

      roottree_model->Fill();
    }

    printf("Time taken to generate weighted X_ModelPDF tree (%u events): %.2fs\n",
           nevents_model_tree, (double)(clock() - tStart_mtree) / CLOCKS_PER_SEC);
  }

  // Generate the events [Model]

  clock_t tStart = clock();

  const unsigned int nevents = 3000000;
  const unsigned int printStride = std::max(1u, nevents / 10);
  long unsigned int D0count = 0;
  long unsigned int Dst0count = 0;
  long unsigned int Dst0Bcount = 0;
  for( unsigned int i=0; i<nevents; ++i )
  {
    const bool printProgress = (i % printStride == 0);
    //std::cout << "for" << std::endl;
    if (printProgress) std::cout << i << " of " << nevents << " events generated" << std::endl;
    EvtVector4R pInit_evt = pInit;
    if (use_variable_X_mass)
    {
      double m_evt = EvtPDL::getMass(theId);
      for (int tries = 0; tries < 1000 && m_evt <= m_thresh_X; ++tries)
      {
        m_evt = EvtPDL::getMass(theId);
      }
      if (m_evt <= m_thresh_X) m_evt = mass;
      pInit_evt.set(m_evt, 0.0, 0.0, 0.0);
    }
    EvtParticle* const baseParticle = EvtParticleFactory::particleFactory(theId, pInit_evt);

	//std::cout << "fors" << std::endl;
    myGenerator.generateDecay(baseParticle);
	//std::cout << "forw" << std::endl;

    if (printProgress) {
    const EvtId theIdDst = EvtPDL::getId("D*0");
    const double minmassDst = EvtPDL::getMinMass(theIdDst);
    const double maxmassDst = EvtPDL::getMaxMass(theIdDst);
    std::cout << "D* min mass: " << minmassDst  << " D* max mass: " << maxmassDst << "\n";
    }

    if (printProgress) std::cout << " event generated" << std::endl;

    bool matchD0    = (baseParticle->getDaug(0)->getName() == "D0");
    bool matchDst0  = (baseParticle->getDaug(0)->getName() == "D*0");
    bool matchDst0B = (baseParticle->getDaug(0)->getName() == "anti-D*0");

    bool matchGamma = (baseParticle->getNDaug() > 1 && baseParticle->getDaug(1)->getName() == "gamma")
                   || ((matchDst0 || matchDst0B) && baseParticle->getDaug(0)->getNDaug() > 1
                       && baseParticle->getDaug(0)->getDaug(1)->getName() == "gamma");

    EvtVector4R p_X;
    EvtVector4R p_D0; 
    EvtVector4R p_pi0;
    EvtVector4R p_D0B;
    if (matchD0)
    {
      matchCode = 1;
      D0count++;
      p_X   = baseParticle->getP4Lab();
      p_D0  = baseParticle->getDaug(0)->getP4Lab();
      p_pi0 = baseParticle->getDaug(1)->getP4Lab();
      p_D0B = baseParticle->getDaug(2)->getP4Lab();
    }
    else if (matchDst0)
    {
      matchCode = 2;
      Dst0count++;
      p_X  = baseParticle->getP4Lab();
      p_D0  = baseParticle->getDaug(0)->getDaug(0)->getP4Lab();
      p_pi0 = baseParticle->getDaug(0)->getDaug(1)->getP4Lab();
      p_D0B = baseParticle->getDaug(1)->getP4Lab();
    }
    else if (matchDst0B)
    {
      matchCode = 3;
      Dst0Bcount++;
      p_X  = baseParticle->getP4Lab();
      p_D0  = baseParticle->getDaug(1)->getP4Lab();
      p_pi0 = baseParticle->getDaug(0)->getDaug(1)->getP4Lab();
      p_D0B = baseParticle->getDaug(0)->getDaug(0)->getP4Lab();
    }
    else 
    {
      std::cerr << "Should not have ended up here." << std::endl;
    }

    if (printProgress) std::cout << " stage 2" << std::endl;

    px_D0 =  p_D0.get(1);
    py_D0 =  p_D0.get(2);
    pz_D0 =  p_D0.get(3);
    E_D0  =  p_D0.get(0);
    px_pi0 = p_pi0.get(1);
    py_pi0 = p_pi0.get(2);
    pz_pi0 = p_pi0.get(3);
    E_pi0  = p_pi0.get(0);
    px_D0B = p_D0B.get(1);
    py_D0B = p_D0B.get(2);
    pz_D0B = p_D0B.get(3);
    E_D0B  = p_D0B.get(0);
    px_X = p_X.get(1);
    py_X = p_X.get(2);
    pz_X = p_X.get(3);
    E_X  = p_X.get(0);
    s_D0pi0 = (p_pi0+p_D0).mass2();
    s_D0Bpi0 = (p_pi0+p_D0B).mass2();
    s_D0D0B = (p_D0+p_D0B).mass2();
    pmag_D0 = p_D0.d3mag();
    pmag_D0B = p_D0B.d3mag();
    pmag_pi0 = p_pi0.d3mag();

    Delta_E = (p_X.mass() - (p_D0.get(0) + p_D0B.get(0))); // rest frame of the X
    Delta_m = (p_X.mass() - (p_D0 + p_D0B).mass()); // invariant

    double cosangleD0D0B = (pmag_D0 > 0.0 && pmag_D0B > 0.0)
        ? std::max(-1.0, std::min(1.0, p_D0.dot(p_D0B) / (pmag_D0 * pmag_D0B))) : 0.0;
    double cosangleD0pi0 = (pmag_D0 > 0.0 && pmag_pi0 > 0.0)
        ? std::max(-1.0, std::min(1.0, p_D0.dot(p_pi0) / (pmag_D0 * pmag_pi0))) : 0.0;
    double cosangleD0Bpi0 = (pmag_D0B > 0.0 && pmag_pi0 > 0.0)
        ? std::max(-1.0, std::min(1.0, p_D0B.dot(p_pi0) / (pmag_D0B * pmag_pi0))) : 0.0;

    CosTh_D0D0B = cosangleD0D0B;
    CosTh_D0pi0 = cosangleD0pi0;
    CosTh_D0Bpi0 = cosangleD0Bpi0;

    if (printProgress) std::cout << " stage 3" << std::endl;

    if (nevents <= 50) // only make full printout for tiny samples
    {
      std::cout << "baseParticle->getDaug(0)->getName(): " << baseParticle->getDaug(0)->getName() ;
      std::cout << "  match D0: " << matchD0 ;
      std::cout << "  match D*0: " << matchDst0 ;
      std::cout << "  match anti-D*0: " << matchDst0B << std::endl;
      std::cout << "  cosangleD0D0B: " << cosangleD0D0B << std::endl;
    }

    if (D0count%100000 == 0 && D0count != 0) std::cout << "XtoD0Dbar0pi0.cpp: Events generated: " << D0count << std::endl;

    baseParticle->deleteTree();

    if (printProgress) std::cout << " stage 4" << std::endl;

    roottree->Fill();

    if (printProgress)  std::cout << "match" << matchGamma << std::endl;
    if (printProgress)  std::cout << "i" << i << std::endl;

    if (i == 0)
    {
      // Note: diagnostic h_* histograms are booked once at i == 0 using matchGamma of the
      // first event, so they assume the .dec file does not mix pi0 and gamma modes in one job.
      const double M_hist_max = use_variable_X_mass
          ? std::max(mass, EvtPDL::getMaxMass(theId))
          : mass;
      const double mD0_h   = EvtPDL::getMeanMass(EvtPDL::getId("D0"));
      const double mD0B_h  = EvtPDL::getMeanMass(EvtPDL::getId("anti-D0"));

      if (matchGamma)
      {
        const double s12_hi_g = std::max(4.035, (M_hist_max - mD0B_h) * (M_hist_max - mD0B_h) + 0.005);
        const double s13_hi_g = std::max(15.00, M_hist_max * M_hist_max + 0.005);
        const double E1_max_g = (M_hist_max * M_hist_max + mD0_h * mD0_h - mD0B_h * mD0B_h) / (2.0 * M_hist_max);
        const double E2_max_g = (M_hist_max * M_hist_max - (mD0_h + mD0B_h) * (mD0_h + mD0B_h)) / (2.0 * M_hist_max);
        const double pD_hi_g  = std::max(0.55, 1.05 * std::sqrt(std::max(0.0, E1_max_g * E1_max_g - mD0_h * mD0_h)));
        const double pg_hi_g  = std::max(0.15, 1.05 * std::max(0.0, E2_max_g));

        for (int ii=0; ii<m; ii++)
        {
          h_DalitzPlot[ii] = new TH2D(TString::Format("h_DalitzPlot_%d", ii), "", 300, 3.435, s12_hi_g, 300, 3.435, s12_hi_g);
          h_DalitzPlotE[ii] = new TH2D(TString::Format("h_DalitzPlotE_%d", ii), "", 300, 3.932, 4.032, 300, 3.932, 4.032);
          h_DalitzPlot2[ii] = new TH2D(TString::Format("h_DalitzPlot2_%d", ii), "", 300, 3.435, s12_hi_g, 280, 13.90, s13_hi_g);
          h_cosangleD0D0B[ii] = new TH1D(TString::Format("h_cosangleD0D0B_%d", ii), "", 110, -1.1, 1.1);
          h_cosangleD0pi0[ii] = new TH1D(TString::Format("h_cosangleD0pi0_%d", ii), "", 110, -1.1, 1.1);
          h_cosangleD0Bpi0[ii] = new TH1D(TString::Format("h_cosangleD0Bpi0_%d", ii), "", 110, -1.1, 1.1);
          h_pmag_D0[ii] = new TH1D(TString::Format("h_pmag_D0_%d", ii), "", 130, 0, pD_hi_g);
          h_pmag_D0B[ii] = new TH1D(TString::Format("h_pmag_D0B_%d", ii), "", 130, 0, pD_hi_g);
          h_pmag_pi0[ii] = new TH1D(TString::Format("h_pmag_pi0_%d", ii), "", 150, 0, pg_hi_g);
        }
      }
      else
      {
        const double mpi0_h  = EvtPDL::getMeanMass(EvtPDL::getId("pi0"));
        const double s12_hi_h = std::max(4.035, (M_hist_max - mD0B_h) * (M_hist_max - mD0B_h) + 0.005);
        const double s13_hi_h = std::max(13.97, (M_hist_max - mpi0_h) * (M_hist_max - mpi0_h) + 0.005);
        const double E1_max_h = (M_hist_max * M_hist_max + mD0_h * mD0_h - (mpi0_h + mD0B_h) * (mpi0_h + mD0B_h)) / (2.0 * M_hist_max);
        const double E2_max_h = (M_hist_max * M_hist_max + mpi0_h * mpi0_h - (mD0_h + mD0B_h) * (mD0_h + mD0B_h)) / (2.0 * M_hist_max);
        const double pD_hi_h  = std::max(0.13, 1.05 * std::sqrt(std::max(0.0, E1_max_h * E1_max_h - mD0_h * mD0_h)));
        const double ppi_hi_h = std::max(0.06, 1.05 * std::sqrt(std::max(0.0, E2_max_h * E2_max_h - mpi0_h * mpi0_h)));

        for (int ii=0; ii<m; ii++)
        {
          h_DalitzPlot[ii] = new TH2D(TString::Format("h_DalitzPlot_%d", ii), "", 300, 3.995, s12_hi_h, 300, 3.995, s12_hi_h);
          h_DalitzPlotE[ii] = new TH2D(TString::Format("h_DalitzPlotE_%d", ii), "", 300, 4.017, 4.032, 300, 4.017, 4.032);
          h_DalitzPlot2[ii] = new TH2D(TString::Format("h_DalitzPlot2_%d", ii), "", 300, 3.995, s12_hi_h, 280, 13.90, s13_hi_h);
          h_cosangleD0D0B[ii] = new TH1D(TString::Format("h_cosangleD0D0B_%d", ii), "", 110, -1.1, 1.1);
          h_cosangleD0pi0[ii] = new TH1D(TString::Format("h_cosangleD0pi0_%d", ii), "", 110, -1.1, 1.1);
          h_cosangleD0Bpi0[ii] = new TH1D(TString::Format("h_cosangleD0Bpi0_%d", ii), "", 110, -1.1, 1.1);
          h_pmag_D0[ii] = new TH1D(TString::Format("h_pmag_D0_%d", ii), "", 130, 0, pD_hi_h);
          h_pmag_D0B[ii] = new TH1D(TString::Format("h_pmag_D0B_%d", ii), "", 130, 0, pD_hi_h);
          h_pmag_pi0[ii] = new TH1D(TString::Format("h_pmag_pi0_%d", ii), "", 150, 0, ppi_hi_h);
        }
      }
    }
    h_DalitzPlot[0]->Fill(s_D0pi0, s_D0Bpi0);
    h_DalitzPlotE[0]->Fill(s_D0pi0, s_D0Bpi0);
    h_DalitzPlot2[0]->Fill(s_D0pi0, s_D0D0B);
    h_pmag_D0[0]->Fill(pmag_D0);
    h_pmag_D0B[0]->Fill(pmag_D0B);
    h_pmag_pi0[0]->Fill(pmag_pi0);
    h_cosangleD0D0B[0]->Fill(cosangleD0D0B);
    h_cosangleD0pi0[0]->Fill(cosangleD0pi0);
    h_cosangleD0Bpi0[0]->Fill(cosangleD0Bpi0);
    
    if (printProgress) std::cout << " stage 5" << std::endl;

    for (int ii=1; ii<m; ii++)
    {
      if (matchCode == ii)
      {
        h_DalitzPlot[ii]->Fill(s_D0pi0, s_D0Bpi0);
        h_DalitzPlotE[ii]->Fill(s_D0pi0, s_D0Bpi0);
        h_DalitzPlot2[ii]->Fill(s_D0pi0, s_D0D0B);
        h_pmag_D0[ii]->Fill(pmag_D0);
        h_pmag_D0B[ii]->Fill(pmag_D0B);
        h_pmag_pi0[ii]->Fill(pmag_pi0);
        h_cosangleD0D0B[ii]->Fill(cosangleD0D0B);
        h_cosangleD0pi0[ii]->Fill(cosangleD0pi0);
        h_cosangleD0Bpi0[ii]->Fill(cosangleD0Bpi0);
      }
      if (ii == (m-1) && (matchCode == 2 || matchCode == 3))
      {
        h_DalitzPlot[ii]->Fill(s_D0pi0, s_D0Bpi0);
        h_DalitzPlotE[ii]->Fill(s_D0pi0, s_D0Bpi0);
        h_DalitzPlot2[ii]->Fill(s_D0pi0, s_D0D0B);
        h_pmag_D0[ii]->Fill(pmag_D0);
        h_pmag_D0B[ii]->Fill(pmag_D0B);
        h_pmag_pi0[ii]->Fill(pmag_pi0);
        h_cosangleD0D0B[ii]->Fill(cosangleD0D0B);
        h_cosangleD0pi0[ii]->Fill(cosangleD0pi0);
        h_cosangleD0Bpi0[ii]->Fill(cosangleD0Bpi0);
      }
      if (printProgress) std::cout << " stage 5-b" << std::endl;
    }
    if (printProgress) std::cout << " stage 6" << std::endl;
  }
  delete myRandomEngine;


  std::cout << "X(3872)->D0D0Bpi0: " << D0count << "   X(3872)->Dst0D0B: " << Dst0count << "   X(3872)->Dst0BD0: " << Dst0Bcount << std::endl;
  printf("Time taken to generate events: %.2fs\n", (double)(clock() - tStart)/CLOCKS_PER_SEC);

  if (make_pdf_plots)
  {
  TCanvas* const canvas = new TCanvas("canvas", "", 600, 600);
  TCanvas* const canvasE = new TCanvas("canvasE", "", 600, 600);
  TCanvas* const canvas2 = new TCanvas("canvas2", "", 600, 600);
  TCanvas* const canvasAll = new TCanvas("canvasAll", "", 600, 600);

  for (int ii=0; ii<m; ii++)
  {
    canvas->cd();
    canvas->SetLeftMargin(0.15);
    canvas->SetBottomMargin(0.10);
    canvas->SetRightMargin(0.16);
    h_DalitzPlot[ii]->SetTitle("X(3872) #rightarrow D^{0} #bar{D^{0}} #pi^{0};m^{2}_{D^{0}#pi^{0}} (GeV^{2}/c^{4});m^{2}_{#bar{D^{0}}#pi^{0}} (GeV^{2}/c^{4})");
    h_DalitzPlot[ii]->Draw("COLZ");
    canvas->Update();
    TPaveStats *stat_canvas = (TPaveStats*)(h_DalitzPlot[ii]->FindObject("stats"));
    if (stat_canvas) {
      // std::cout << " OLD X1NDC: " << stat_canvas->GetX1NDC() << " X2NDC: " << stat_canvas->GetX2NDC() ;
      // std::cout << " Y1NDC: " << stat_canvas->GetY1NDC() << " Y2NDC: " << stat_canvas->GetY2NDC() << std::endl;
      stat_canvas->SetX1NDC(0.20); stat_canvas->SetX2NDC(0.30);
      stat_canvas->SetY1NDC(0.75); stat_canvas->SetY2NDC(0.85);
      // std::cout << " NEW X1NDC: " << stat_canvas->GetX1NDC() << " X2NDC: " << stat_canvas->GetX2NDC() ;
      // std::cout << " Y1NDC: " << stat_canvas->GetY1NDC() << " Y2NDC: " << stat_canvas->GetY2NDC() << std::endl;
      stat_canvas->Draw();
    } 
    else {
      std::cerr << "No stats box found!\n";
    }
    canvas->Print(TString::Format("XtoD0Dbar0pi0_%d.pdf(", ii));

    canvasE->cd();
    canvasE->SetLeftMargin(0.15);
    canvasE->SetBottomMargin(0.10);
    canvasE->SetRightMargin(0.16);
    h_DalitzPlotE[ii]->SetTitle("X(3872) #rightarrow D^{0} #bar{D^{0}} #pi^{0};m^{2}_{D^{0}#pi^{0}} (GeV^{2}/c^{4});m^{2}_{#bar{D^{0}}#pi^{0}} (GeV^{2}/c^{4})");
    h_DalitzPlotE[ii]->Draw("COLZ");
    canvasE->Update();
    TPaveStats *stat_canvasE = (TPaveStats*)(h_DalitzPlotE[ii]->FindObject("stats"));
    if (stat_canvasE) {
      // std::cout << " OLD X1NDC: " << stat_canvasE->GetX1NDC() << " X2NDC: " << stat_canvasE->GetX2NDC() ;
      // std::cout << " Y1NDC: " << stat_canvasE->GetY1NDC() << " Y2NDC: " << stat_canvasE->GetY2NDC() << std::endl;
      stat_canvasE->SetX1NDC(0.20); stat_canvasE->SetX2NDC(0.30);
      stat_canvasE->SetY1NDC(0.75); stat_canvasE->SetY2NDC(0.85);
      // std::cout << " NEW X1NDC: " << stat_canvasE->GetX1NDC() << " X2NDC: " << stat_canvasE->GetX2NDC() ;
      // std::cout << " Y1NDC: " << stat_canvasE->GetY1NDC() << " Y2NDC: " << stat_canvasE->GetY2NDC() << std::endl;
      stat_canvasE->Draw();
    } 
    else {
      std::cerr << "No stats box found!\n";
    }
    canvasE->Print(TString::Format("XtoD0Dbar0pi0_%d.pdf", ii));

    canvas2->cd();
    canvas2->SetLeftMargin(0.15);
    canvas2->SetBottomMargin(0.10);
    canvas2->SetRightMargin(0.16);
    h_DalitzPlot2[ii]->SetTitle("X(3872) #rightarrow D^{0} #bar{D^{0}} #pi^{0};m^{2}_{D^{0}#pi^{0}} (GeV^{2}/c^{4});m^{2}_{D^{0}#bar{D^{0}}} (GeV^{2}/c^{4})");
    h_DalitzPlot2[ii]->Draw("COLZ");
    canvas2->Update();
    TPaveStats *stat_canvas2 = (TPaveStats*)(h_DalitzPlot2[ii]->FindObject("stats"));
    if (stat_canvas2) {
      // std::cout << " OLD X1NDC: " << stat_canvas2->GetX1NDC() << " X2NDC: " << stat_canvas2->GetX2NDC() ;
      // std::cout << " Y1NDC: " << stat_canvas2->GetY1NDC() << " Y2NDC: " << stat_canvas2->GetY2NDC() << std::endl;
      stat_canvas2->SetX1NDC(0.70); stat_canvas2->SetX2NDC(0.80);
      stat_canvas2->SetY1NDC(0.75); stat_canvas2->SetY2NDC(0.85);
      // std::cout << " NEW X1NDC: " << stat_canvas2->GetX1NDC() << " X2NDC: " << stat_canvas2->GetX2NDC() ;
      // std::cout << " Y1NDC: " << stat_canvas2->GetY1NDC() << " Y2NDC: " << stat_canvas2->GetY2NDC() << std::endl;
      stat_canvas2->Draw();
    } 
    else {
      std::cerr << "No stats box found!\n";
    }
    canvas2->Print(TString::Format("XtoD0Dbar0pi0_%d.pdf", ii));

    canvasAll->cd();
    TObjArray *mycopy = (TObjArray*) roottree->GetListOfBranches()->Clone(); 
    mycopy->SetOwner(kFALSE); 
    mycopy->Sort();
    for(int j = 0; j < mycopy->GetEntries(); ++j) 
    {
      if (ii == m-1)
      {
        roottree->Draw(TString(mycopy->At(j)->GetName())+" >> h_"+TString(mycopy->At(j)->GetName()), "matchCode == 2 || matchCode == 3");
      }
      else if (ii == 0)
      {
        roottree->Draw(TString(mycopy->At(j)->GetName())+" >> h_"+TString(mycopy->At(j)->GetName()));
      }
      else
      {
        roottree->Draw(TString(mycopy->At(j)->GetName())+" >> h_"+TString(mycopy->At(j)->GetName()),TString::Format("matchCode == %d", ii));
      }
      canvasAll->Update();
      // canvasAll->ls();
      TH1 *hist_x = (TH1*)canvasAll->GetPrimitive( ("h_"+TString(mycopy->At(j)->GetName())).Data() ) ;
      TPaveStats *stat_canvasAll = hist_x ? (TPaveStats*)(hist_x->FindObject("stats")) : nullptr;
      if (stat_canvasAll) {
        stat_canvasAll->SetX1NDC(0.85); stat_canvasAll->SetX2NDC(0.95);
        stat_canvasAll->SetY1NDC(0.85); stat_canvasAll->SetY2NDC(0.95);
      }
      canvasAll->Print(TString::Format("XtoD0Dbar0pi0_%d.pdf", ii));
    }

    canvasAll->Print(TString::Format("XtoD0Dbar0pi0_%d.pdf]", ii));

  }
  }

  rootfile->Write();
  rootfile->Close();

  return 0;
}
