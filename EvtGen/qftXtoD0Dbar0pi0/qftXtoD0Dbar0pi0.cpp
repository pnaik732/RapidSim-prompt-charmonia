// qftXtoD0D0bar0pi0.cpp
// Paras Naik with assistance from Jeremy Dalseno
// 2026 update with assistance from Google Gemini and Google Antigravity

#include <algorithm>
#include <array>
#include <cmath>
#include <ctime>
#include <iostream>
#include <fstream>

#include "TCanvas.h"
#include "TColor.h"
#include "TFile.h"
#include "TGenPhaseSpace.h"
#include "TH1.h"
#include "TH2.h"
#include "TLegend.h"
#include "TLorentzVector.h"
#include "TRandom.h"
#include "TStyle.h"
#include "TMath.h"
#include "TTree.h"
#include "TPaveStats.h"
#include "TPaveText.h"

#include "include/qft++.h"

// Shared amplitude configuration (used by both GetAmp_DstD and GetPdf_DstD)
// Note: EvtXtoD0D0Bpi0.cpp (EvtGen) uses q = p1 - p2 in L1 and L2, whereas qft++ uses
// q = 0.5*(p1 - p2) (giving an extra factor of 1/4 in L2 relative to L1).
// Pure S-wave or pure D-wave shapes match directly, while a coherent S+D
// mixture comparison requires accounting for the relative a_D / a_S normalization:
//   (a_D / a_S)_{qft++} = 4 * (a_D / a_S)_{EvtGen}
const std::complex<double> kAmpS(1.0, 0.0);
const std::complex<double> kAmpD(0.0, 0.0);
const bool kIncludeAntiDst0 = true; // set true to coherently add anti-D*0 D0

double gen_amp2( const double& X_mass,
		 const double& Dst0_mass, const double& Dst0_width,
		 bool use_bw_importance_sampling = true );

void generate_flat_event( TGenPhaseSpace& generator );

int main()
{
  // Note: This script fixes X_mass = 3.87169 GeV (zero width), whereas evt.pdl
  // in EvtXtoD0D0Bpi0.cpp gives X_1(3872) a 1.2 MeV width—so expect the EvtGen
  // Dalitz plot boundary to look slightly softer than the crisp boundary here
  // unless you also set the X(3872) width to zero in EvtGen.
  const double X_mass = 3.87169;
  const double Dst0_mass = 2.00685;
  const double Dst0_width  = 0.000043; // realistic physical width
                                       // from Voloshin 2003 paper
  //const double Dst0_width  = 0.0021;   // current upper limit
  //                                     // for testing only! (e.g. Old comparison with EvtGen)

  // When true, use 2-channel Breit-Wigner (Cauchy) importance sampling across
  // both m^2(D0 pi0) and m^2(anti-D0 pi0) and reject by pdf / q_density; this
  // yields the exact same target distribution much faster than uniform phase
  // space. Set false to fall back to uniform TGenPhaseSpace hit-or-miss.
  const bool use_bw_importance_sampling = true;

  double int_pdf = gen_amp2( X_mass, Dst0_mass, Dst0_width, use_bw_importance_sampling );

  std::cout << "int_pdf: " << int_pdf << std::endl;

  return 0;
}

Vector4<double> ROOTtoqft( const TLorentzVector& pROOT )
{
  const Vector4<double> pqft( pROOT.E(), pROOT.Px(), pROOT.Py(), pROOT.Pz() );

  return pqft;
}

double get_q( const double& mab, const double& ma, const double& mb )
{
  const double mab2 = mab*mab;
  const double ma_p_mb2 = (ma + mb)*(ma + mb);
  const double ma_m_mb2 = (ma - mb)*(ma - mb);

  const double q = sqrt((mab2-ma_p_mb2)*(mab2-ma_m_mb2))/(2.0*mab);

  return q;
}

double bwbf( const double& q, const double& d, const unsigned int& L )
{
  //Particle "radius" in (GeV/c)^-1
  //const double d = 1.0;
  const double z = q*q*d*d;

  double B;
  if( L == 0 )
    B = 1.0;
  else if( L == 1 )
    B = sqrt((2.0*z)/(1.0+z));
  else if( L == 2 )
    B = sqrt((13.0*z*z)/(((z-3.0)*(z-3.0))+(9.0*z)));
  else{
    std::cout << "ERROR: L>2" << std::endl;
    exit(1);
  }

  return B;
}

double bwbf( const double& q, const double& q0, const double& d, const unsigned int& L )
{
  //Particle "radius" in (GeV/c)^-1
  //const double d = 1.0;
  const double z = q*q*d*d;
  const double z0 = q0*q0*d*d;

  double Bp;
  if( L == 0 )
    Bp = 1.0;
  else if( L == 1 )
    Bp = sqrt((1.0+z0)/(1.0+z));
  else if( L == 2 )
    Bp = sqrt((((z0-3.0)*(z0-3.0))+(9.0*z0))/(((z-3.0)*(z-3.0))+(9.0*z)));
  else{
    std::cout << "ERROR: L>2" << std::endl;
    exit(1);
  }

  return Bp;
}

double bwbfHQ( const double& q, const double& d, const unsigned int& L )
{
  //Particle "radius" in (GeV/c)^-1
  //const double d = 1.0;
  const double z = q*q*d*d;

  double B;
  if( L == 0 )
    B = 1.0;
  else if( L == 1 )
    B = sqrt( 1.0 / (1.0 + z) );
  else if( L == 2 )
    B = sqrt( 1.0 / (9.0 + 3.0*z + z*z) );
  else{
    std::cout << "ERROR: L>2" << std::endl;
    exit(1);
  }

  return B;
}

double bwbfHQ( const double& q, const double& q0, const double& d, const unsigned int& L )
{
  //Particle "radius" in (GeV/c)^-1
  //const double d = 1.0;
  const double z = q*q*d*d;
  const double z0 = q0*q0*d*d;

  double Bp;
  if( L == 0 )
    Bp = 1.0;
  else if( L == 1 )
    Bp = sqrt( 1.0 / (1.0 + z) ) / sqrt( 1.0 / (1.0 + z0) );
  else if( L == 2 )
    Bp = sqrt( 1.0 / (9.0 + 3.0*z + z*z) ) / sqrt( 1.0 / (9.0 + 3.0*z0 + z0*z0) );
  else{
    std::cout << "ERROR: L>2" << std::endl;
    exit(1);
  }

  return Bp;
}

std::complex<double> bw( const double& m, const double& m0,
			 const double& Gamma0,
			 const double& q, const double& q0,
			 const unsigned int& L )
{
  const double s = m*m;
  const double s0 = m0*m0;
  const double d = 1.5;

  const double Gamma =
    Gamma0*m0/m*pow(q/q0,(2*L)+1)*
    bwbfHQ(q,q0,d,L)*bwbfHQ(q,q0,d,L); // using HQ barrier factors
                                       // as in JHEP 05 (2017) 143

  const std::complex<double> bw_pdf =
    1.0/(std::complex<double>(s0 - s,-m0*Gamma));

  return bw_pdf;
}

double s23_min( const double& s12, const double& M,
                const double& m1, const double& m2, const double& m3 )
{
  const double E2star = (s12 - (m1*m1) + (m2*m2))/2.0/sqrt(s12);
  const double E3star = (M*M - s12 - (m3*m3))/2.0/sqrt(s12);

  const double s23_min =
    ((E2star + E3star)*(E2star + E3star)) -
    ((sqrt((E2star*E2star) - (m2*m2)) + sqrt((E3star*E3star) - (m3*m3)))*
     (sqrt((E2star*E2star) - (m2*m2)) + sqrt((E3star*E3star) - (m3*m3))));

  return s23_min;
}

double s23_max( const double& s12, const double& M,
                const double& m1, const double& m2, const double& m3 )
{
  const double E2star = (s12 - (m1*m1) + (m2*m2))/2.0/sqrt(s12);
  const double E3star = (M*M - s12 - (m3*m3))/2.0/sqrt(s12);

  const double s23_max =
    ((E2star + E3star)*(E2star + E3star)) -
    ((sqrt((E2star*E2star) - (m2*m2)) - sqrt((E3star*E3star) - (m3*m3)))*
     (sqrt((E2star*E2star) - (m2*m2)) - sqrt((E3star*E3star) - (m3*m3))));

  return s23_max;
}

bool inside_phsp( const double& s12, const double& s23, const double& M,
		  const double& m1, const double& m2, const double& m3 )
{
  bool phsp_ok = false;

  const double s12min = (m1 + m2)*(m1 + m2);
  const double s12max = (M - m3)*(M - m3);

  if( s12 < s12min )
    return phsp_ok;
  if( s12max < s12 )
    return phsp_ok;

  const double s23min = s23_min(s12, M, m1, m2, m3);
  const double s23max = s23_max(s12, M, m1, m2, m3);

  if( s23 < s23min )
    return phsp_ok;
  if( s23max < s23 )
    return phsp_ok;

  phsp_ok = true;

  return phsp_ok;
}

std::complex<double>
GetAmp_DstD( const TLorentzVector& p4D0,
	      const TLorentzVector& p4pi0, const TLorentzVector& p4D0B,
	      const double& X_mass, const double& Dst0_mass, const double& Dst0_width,
	      const Spin& mz )
{
  const double D0_mass = 1.86483; // PDG 2018
  const double pi0_mass = 0.1349770; // PDG 2018

  // Blatt-Weisskopf barrier factors
  const TLorentzVector p4D0pi0 = p4D0 + p4pi0;
  const TLorentzVector p43pi = p4D0pi0 + p4D0B;

  const double q_X = get_q(p43pi.M(), p4D0pi0.M(), p4D0B.M());
  // // WARNING: q0_X sits just ~0.01 MeV above threshold (3.87169 vs 2.00685 + 1.86483 = 3.87168 GeV),
  // // so get_q(X_mass, Dst0_mass, D0_mass) will return NaN if a slightly lower X_mass is ever tested.
  // const double q0_X = get_q(X_mass, Dst0_mass, D0_mass); // no longer used
  const double q_Dst0 = get_q(p4D0pi0.M(), D0_mass, pi0_mass);
  const double q0_Dst0 = get_q(Dst0_mass, D0_mass, pi0_mass);

  // "Unnormalized" barrier factors
  // const double B_0 = bwbf(q_X, 1.5, 0)*bwbf(q_Dst0, 1.5, 1);
  // const double B_2 = bwbf(q_X, 1.5, 2)*bwbf(q_Dst0, 1.5, 1); // PN:  this looks like D-wave

  // pre-HQ
  // Use normalized barrier factors in a covariant tensor formalism
  // const double B_0 = bwbf(q_X, q0_X, 1.5, 0)*bwbf(q_Dst0, q0_Dst0, 1.5, 1);
  // const double B_2 = bwbf(q_X, q0_X, 1.5, 2)*bwbf(q_Dst0, q0_Dst0, 1.5, 1); // PN:  this looks like D-wave

  // We use standard HQ barrier factors (see JHEP 05 (2017) 143)
  const double B_0 = bwbfHQ(q_X, 1.5, 0)*bwbfHQ(q_Dst0, 1.5, 1);
  const double B_2 = bwbfHQ(q_X, 1.5, 2)*bwbfHQ(q_Dst0, 1.5, 1); // PN:  this looks like D-wave

  // Zemach tensor
  const Vector4<double> pqft4P0 = ROOTtoqft(p4D0);
  const Vector4<double> pqft4P1 = ROOTtoqft(p4pi0);
  const Vector4<double> pqft4P2 = ROOTtoqft(p4D0B);

  const Vector4<double> pqft4P0P1P2 = pqft4P0+pqft4P1+pqft4P2;
  const Vector4<double> pqft4P0P1 = pqft4P0+pqft4P1;

  const Spin S_1(1);
  PolVector eps_A(S_1); //Spin-1 [Axial = X]
  PolVector eps_V(S_1); //Spin-1 [normal = D*]
  eps_A.SetP4(pqft4P0P1P2, pqft4P0P1P2.M()); //Off-shell
  eps_V.SetP4(pqft4P0P1, pqft4P0P1.M()); //Off-shell

  OrbitalTensor L2_A(2);
  OrbitalTensor L1_V(1);

  L2_A.SetP4(pqft4P0P1, pqft4P2); // X -> D* D0B
  L1_V.SetP4(pqft4P0, pqft4P1); // D* -> D0 pi0

//  const Tensor< complex<double> > SF_DtoAP0_AtoVP1_VtoP2P3 = eps_A(mz)*(eps_V.Projector()*(pqft4P0-pqft4P1));//S-wave
//  const Tensor< complex<double> > SF_DtoAP0_AtoVP1_VtoP2P3 = eps_A(mz)*(pqft4P0P1-pqft4P2)*(pqft4P0P1P2*(eps_V.Projector()*(pqft4P0-pqft4P1)));//D-wave

  complex<double> as = kAmpS;
  complex<double> ad = kAmpD;

  const Tensor< complex<double> > SF_AtoVP1_VtoP2P3_0 =
	as * eps_A(mz) * L1_V ;
  const Tensor< complex<double> > SF_AtoVP1_VtoP2P3_2 =
	ad * eps_A(mz) * (L2_A | L1_V);

//  const double Z = SF_DtoAP0_AtoVP1_VtoP2P3().real();

  const complex<double> Z_0 = SF_AtoVP1_VtoP2P3_0();
  const complex<double> Z_2 = SF_AtoVP1_VtoP2P3_2();

  // Line shape
  const std::complex<double> T =
    bw( p4D0pi0.M(), Dst0_mass, Dst0_width, q_Dst0, q0_Dst0, 1);

  return B_0*Z_0*T + B_2*Z_2*T;
}

std::complex<double>
GetTotalAmp( const TLorentzVector& p4D0,
             const TLorentzVector& p4pi0, const TLorentzVector& p4D0B,
             const double& X_mass, const double& Dst0_mass, const double& Dst0_width,
             const Spin& mz )
{
  std::complex<double> amp =
    GetAmp_DstD( p4D0, p4pi0, p4D0B, X_mass, Dst0_mass, Dst0_width, mz );
  if (kIncludeAntiDst0) {
    amp += GetAmp_DstD( p4D0B, p4pi0, p4D0, X_mass, Dst0_mass, Dst0_width, mz );
  }
  return amp;
}

std::array<std::complex<double>, 3>
ComputeSWaveVec( const TLorentzVector& p4A,
                 const TLorentzVector& p4Pi, const TLorentzVector& p4B,
                 const double& Dst0_mass, const double& Dst0_width )
{
  const double D0_mass = 1.86483; // PDG 2018
  const double pi0_mass = 0.1349770; // PDG 2018

  const TLorentzVector p4APi = p4A + p4Pi;
  const TLorentzVector p43 = p4APi + p4B;
  const double mAPi = p4APi.M();

  const double q_X = get_q(p43.M(), mAPi, p4B.M());
  const double q_Dst0 = get_q(mAPi, D0_mass, pi0_mass);
  const double q0_Dst0 = get_q(Dst0_mass, D0_mass, pi0_mass);

  const double B_0 = bwbfHQ(q_X, 1.5, 0) * bwbfHQ(q_Dst0, 1.5, 1);
  const std::complex<double> T =
    bw( mAPi, Dst0_mass, Dst0_width, q_Dst0, q0_Dst0, 1);
  const std::complex<double> coeff = B_0 * kAmpS * T;

  const TLorentzVector q = 0.5 * (p4A - p4Pi);
  const TLorentzVector kperp = q - (p4APi.Dot(q) / p4APi.M2()) * p4APi;
  return { coeff * kperp.Px(), coeff * kperp.Py(), coeff * kperp.Pz() };
}

double
GetPdf_DstD( const TLorentzVector& p4D0,
             const TLorentzVector& p4pi0, const TLorentzVector& p4D0B,
             const double& X_mass, const double& Dst0_mass, const double& Dst0_width )
{
  if (kAmpD != std::complex<double>(0.0, 0.0)) {
    double pdf = 0.0;
    for (Spin mz = -1; mz <= +1; mz++) {
      const std::complex<double> amp_DstD =
        GetTotalAmp( p4D0, p4pi0, p4D0B, X_mass, Dst0_mass, Dst0_width, mz );
      pdf += std::norm(amp_DstD);
    }
    return pdf;
  }

  auto v = ComputeSWaveVec( p4D0, p4pi0, p4D0B, Dst0_mass, Dst0_width );
  if (kIncludeAntiDst0) {
    const auto v2 = ComputeSWaveVec( p4D0B, p4pi0, p4D0, Dst0_mass, Dst0_width );
    v[0] += v2[0];
    v[1] += v2[1];
    v[2] += v2[2];
  }

  // For X(3872) at rest, sum_{mz=-1..+1} |eps_A(mz) * V|^2 = |V_x|^2 + |V_y|^2 + |V_z|^2
  return std::norm(v[0]) + std::norm(v[1]) + std::norm(v[2]);
}

void SetMatplotlibViridisPalette()
{
  const Int_t nStops = 9;
  Double_t stops[nStops] = {0.000, 0.125, 0.250, 0.375, 0.500, 0.625, 0.750, 0.875, 1.000};
  Double_t red[nStops]   = {0.267004, 0.281412, 0.244972, 0.190631, 0.147607, 0.119699, 0.208030, 0.430983, 0.993248};
  Double_t green[nStops] = {0.004874, 0.155834, 0.287675, 0.407061, 0.511733, 0.618494, 0.718701, 0.808473, 0.906157};
  Double_t blue[nStops]  = {0.329415, 0.469201, 0.537260, 0.556089, 0.557049, 0.536347, 0.472873, 0.346476, 0.143936};
  TColor::CreateGradientColorTable(nStops, stops, red, green, blue, 255);
  gStyle->SetNumberContours(255);
}

void DrawLogViridisDark(
    TH2D* hist,
    const char* canvasName,
    const char* title,
    const char* outPdf,
    double xMin, double xMax,
    double yMin, double yMax,
    double logDecades = 6.0 )
{
  TCanvas* const c = new TCanvas(canvasName, "", 600, 600);
  c->SetLeftMargin(0.15);
  c->SetBottomMargin(0.10);
  c->SetRightMargin(0.16);
  c->SetBorderMode(0);
  c->SetFillColor(kBlack);
  c->SetFrameFillColor(kBlack);
  c->SetFrameLineColor(kWhite);

  const double zMax = hist->GetMaximum();
  c->SetLogz(zMax > 0.0 ? 1 : 0);

  SetMatplotlibViridisPalette();
  gStyle->SetTitleTextColor(kWhite);

  TH2D* cloned = static_cast<TH2D*>(hist->Clone(TString(hist->GetName()) + "_logdark"));
  if (zMax > 0.0 && logDecades > 0.0) {
    const double zMin = zMax * std::pow(10.0, -logDecades);
    cloned->SetMaximum(zMax);
    cloned->SetMinimum(zMin);
    const double origEntries = cloned->GetEntries();
    for (int ix = 1; ix <= cloned->GetNbinsX(); ++ix) {
      for (int iy = 1; iy <= cloned->GetNbinsY(); ++iy) {
        const double val = cloned->GetBinContent(ix, iy);
        if (val > 0.0 && val < zMin) {
          cloned->SetBinContent(ix, iy, zMin * 1.0001);
        }
      }
    }
    cloned->SetEntries(origEntries);
  }
  cloned->GetXaxis()->SetRangeUser(xMin, xMax);
  cloned->GetYaxis()->SetRangeUser(yMin, yMax);
  for (TAxis* ax : {cloned->GetXaxis(), cloned->GetYaxis(), cloned->GetZaxis()}) {
    ax->SetAxisColor(kWhite);
    ax->SetLabelColor(kWhite);
    ax->SetTitleColor(kWhite);
  }

  cloned->SetTitle(title);
  cloned->Draw("COLZ");
  c->Update();

  TPaveText* titlePave = dynamic_cast<TPaveText*>(c->GetPrimitive("title"));
  if (titlePave) {
    titlePave->SetTextColor(kWhite);
    titlePave->SetFillColor(kBlack);
    titlePave->SetLineColor(kBlack);
  }

  TPaveStats* stat = dynamic_cast<TPaveStats*>(cloned->FindObject("stats"));
  if (stat) {
    stat->SetX1NDC(0.20);
    stat->SetX2NDC(0.30);
    stat->SetY1NDC(0.75);
    stat->SetY2NDC(0.85);
    stat->SetFillColor(kBlack);
    stat->SetTextColor(kWhite);
    stat->SetLineColor(kWhite);
    stat->Draw();
  }

  c->Modified();
  c->Update();
  c->Print(outPdf);

  gStyle->SetTitleTextColor(kBlack);
  delete cloned;
}

void reconstruct_p4_from_dalitz(
    double s12, double s23,
    double M, double m1, double m2, double m3,
    TLorentzVector& p1, TLorentzVector& p2, TLorentzVector& p3 )
{
  const double E3 = (M*M + m3*m3 - s12) / (2.0 * M);
  const double p3_mag = std::sqrt(std::max(0.0, E3*E3 - m3*m3));

  const double E1 = (M*M + m1*m1 - s23) / (2.0 * M);
  const double p1_mag = std::sqrt(std::max(0.0, E1*E1 - m1*m1));

  const double E2 = M - E1 - E3;
  const double s13 = M*M + m1*m1 + m2*m2 + m3*m3 - s12 - s23;

  double cosTh13 = 1.0;
  if (p1_mag > 0.0 && p3_mag > 0.0) {
    cosTh13 = (2.0 * E1 * E3 + m1*m1 + m3*m3 - s13) / (2.0 * p1_mag * p3_mag);
    cosTh13 = std::max(-1.0, std::min(1.0, cosTh13));
  }
  const double sinTh13 = std::sqrt(std::max(0.0, 1.0 - cosTh13*cosTh13));

  p3.SetPxPyPzE(0.0, 0.0, p3_mag, E3);
  p1.SetPxPyPzE(p1_mag * sinTh13, 0.0, p1_mag * cosTh13, E1);
  p2.SetPxPyPzE(-p1.Px(), 0.0, -(p1.Pz() + p3.Pz()), E2);

  // Isotropic 3D orientation in the X rest frame
  const double phi = gRandom->Uniform(2.0 * TMath::Pi());
  const double theta = std::acos(gRandom->Uniform(-1.0, 1.0));
  const double psi = gRandom->Uniform(2.0 * TMath::Pi());
  for (TLorentzVector* p : {&p1, &p2, &p3}) {
    p->RotateZ(phi);
    p->RotateY(theta);
    p->RotateZ(psi);
  }
}

void sample_bw_dalitz(
    double M, double m1, double m2, double m3,
    double m0, double Gamma0,
    double& s12, double& s23, double& q_density )
{
  const double s_min = (m1 + m2) * (m1 + m2);
  const double s_max = (M - m3) * (M - m3);
  const double s0 = m0 * m0;
  const double g = m0 * Gamma0;
  const double th_min = std::atan((s_min - s0) / g);
  const double th_max = std::atan((s_max - s0) / g);
  const double dth = th_max - th_min;

  const double s23_global_min = (m2 + m3) * (m2 + m3);
  const double s23_global_max = (M - m1) * (M - m1);
  const double th23_min = std::atan((s23_global_min - s0) / g);
  const double th23_max = std::atan((s23_global_max - s0) / g);
  const double dth23 = th23_max - th23_min;

  while (true) {
    if (gRandom->Rndm() < 0.5) {
      const double u1 = gRandom->Rndm();
      s12 = s0 + g * std::tan(th_min + u1 * dth);
      if (s12 <= s_min || s12 >= s_max) continue;
      const double lo = s23_min(s12, M, m1, m2, m3);
      const double hi = s23_max(s12, M, m1, m2, m3);
      if (hi <= lo) continue;
      s23 = lo + gRandom->Rndm() * (hi - lo);
    } else {
      const double u1 = gRandom->Rndm();
      s23 = s0 + g * std::tan(th23_min + u1 * dth23);
      if (s23 <= s23_global_min || s23 >= s23_global_max) continue;
      const double lo = s23_min(s23, M, m3, m2, m1);
      const double hi = s23_max(s23, M, m3, m2, m1);
      if (hi <= lo) continue;
      s12 = lo + gRandom->Rndm() * (hi - lo);
    }

    const double span23 = s23_max(s12, M, m1, m2, m3) - s23_min(s12, M, m1, m2, m3);
    const double span12 = s23_max(s23, M, m3, m2, m1) - s23_min(s23, M, m3, m2, m1);
    if (span23 <= 0.0 || span12 <= 0.0) continue;

    const double c12 = (g / dth) / ((s12 - s0)*(s12 - s0) + g*g);
    const double c23 = (g / dth23) / ((s23 - s0)*(s23 - s0) + g*g);
    q_density = 0.5 * (c12 / span23) + 0.5 * (c23 / span12);
    if (q_density > 0.0) break;
  }
}

double gen_amp2( const double& X_mass,
		 const double& Dst0_mass, const double& Dst0_width,
		 bool use_bw_importance_sampling )
{
  const unsigned int nevents = 640000;

  const unsigned int bins = 300;
  const double plot_ll = 3.995;
  const double plot_ul = 4.035;

  TH2D *hdp_plotAmp = new TH2D( Form("h_pdf%f",X_mass), "",
		    bins, plot_ll, plot_ul,
			bins, plot_ll, plot_ul ); // plot the PDF

  TH2D *hdp = new TH2D( Form("h_ev%f",X_mass), "",
		    bins, plot_ll, plot_ul,
			bins, plot_ll, plot_ul ); // generate points on the Dalitz plot

  const double D0_mass = 1.86483; // PDG 2018
  const double pi0_mass = 0.1349770; // PDG 2018

  TLorentzVector X(0.0, 0.0, 0.0, X_mass);
  const std::vector<double> masses = {D0_mass, pi0_mass, D0_mass};

  gRandom->SetSeed(0);
  TGenPhaseSpace event;
  TGenPhaseSpace generator;
  event.SetDecay(X, masses.size(), masses.data());
  generator.SetDecay(X, masses.size(), masses.data());

  double int_phsp = 0.0;
  double pdf_max = 0.0;
  double max_rel_diff = 0.0;
  for( unsigned int i=0; i<nevents; i++){
	if (i%int(nevents/10) == 0) std::cout << i << " of " << nevents << " events generated" << std::endl;
    generate_flat_event(event);
    const TLorentzVector p4D0 = *(event.GetDecay(0));
    const TLorentzVector p4pi0 = *(event.GetDecay(1));
    const TLorentzVector p4D0B = *(event.GetDecay(2));

    const TLorentzVector p4D0pi0 = p4D0+p4pi0;
    const TLorentzVector p4D0Bpi0 = p4D0B+p4pi0;

    const double pdf = GetPdf_DstD( p4D0, p4pi0, p4D0B, X_mass, Dst0_mass, Dst0_width );
    if (i < 100) {
      double pdf_ref = 0.0;
      for (Spin mz = -1; mz <= +1; mz++) {
        pdf_ref += std::norm(GetTotalAmp(p4D0, p4pi0, p4D0B, X_mass, Dst0_mass, Dst0_width, mz));
      }
      const double rel_diff = std::abs(pdf - pdf_ref) / std::max(pdf_ref, 1e-30);
      if (rel_diff > max_rel_diff) max_rel_diff = rel_diff;
      if (max_rel_diff > 1e-10) {
        std::cerr << "ERROR: Self-check failed at event " << i << ": pdf=" << pdf << " pdf_ref=" << pdf_ref << std::endl;
        exit(1);
      }
    }
    int_phsp += pdf;
    hdp_plotAmp->Fill(p4D0pi0.M2(), p4D0Bpi0.M2(), pdf);
    if (pdf > pdf_max) pdf_max = pdf;
  }
  std::cout << nevents << " events generated" << std::endl;
  std::cout << "Self-check vs qft++ (100 events): max relative diff = " << max_rel_diff << std::endl;

  std::cout << "pdf_max = " << pdf_max << std::endl;

  double wiggle = 1.2;
  clock_t tStart = clock();
  unsigned long long ntrials = 0;

  if (use_bw_importance_sampling) {
    const unsigned int n_warmup = std::max(nevents, 100000u);
    double w_max = 0.0;
    for (unsigned int i = 0; i < n_warmup; ++i) {
      double s12 = 0.0, s23 = 0.0, q_density = 0.0;
      sample_bw_dalitz(X_mass, D0_mass, pi0_mass, D0_mass, Dst0_mass, Dst0_width, s12, s23, q_density);
      TLorentzVector p4D0, p4pi0, p4D0B;
      reconstruct_p4_from_dalitz(s12, s23, X_mass, D0_mass, pi0_mass, D0_mass, p4D0, p4pi0, p4D0B);
      const double pdf = GetPdf_DstD(p4D0, p4pi0, p4D0B, X_mass, Dst0_mass, Dst0_width);
      const double w = pdf / q_density;
      if (w > w_max) w_max = w;
    }
    std::cout << "BW importance sampling enabled (w_max = " << w_max << ")" << std::endl;

    for (unsigned int i = 0; i < nevents; ++i) {
      if (i % int(nevents / 10) == 0) std::cout << i << " of " << nevents << " events generated" << std::endl;
      double s12 = 0.0, s23 = 0.0;
      while (true) {
        ++ntrials;
        double q_density = 0.0;
        sample_bw_dalitz(X_mass, D0_mass, pi0_mass, D0_mass, Dst0_mass, Dst0_width, s12, s23, q_density);
        TLorentzVector p4D0, p4pi0, p4D0B;
        reconstruct_p4_from_dalitz(s12, s23, X_mass, D0_mass, pi0_mass, D0_mass, p4D0, p4pi0, p4D0B);
        const double pdf = GetPdf_DstD(p4D0, p4pi0, p4D0B, X_mass, Dst0_mass, Dst0_width);
        const double w = pdf / q_density;
        if (w > wiggle * w_max) {
          std::cout << "ERROR: Weight above 'wiggle' * w_max: " << w << " > " << wiggle * w_max << std::endl;
          exit(1);
        }
        if (gRandom->Uniform(wiggle * w_max) < w) {
          break;
        }
      }
      hdp->Fill(s12, s23);
    }
  } else {
    std::cout << "BW importance sampling disabled (uniform TGenPhaseSpace)" << std::endl;
    for( unsigned int i=0; i<nevents; i++){
      if (i%int(nevents/10) == 0) std::cout << i << " of " << nevents << " events generated" << std::endl;
      TLorentzVector p4D0, p4pi0, p4D0B;
      TLorentzVector p4D0pi0, p4D0Bpi0;
      while(true){
        ++ntrials;
        generate_flat_event(generator);
        const double height = gRandom->Uniform(wiggle*pdf_max);
        p4D0 = *(generator.GetDecay(0));
        p4pi0 = *(generator.GetDecay(1));
        p4D0B = *(generator.GetDecay(2));
        p4D0pi0 = p4D0+p4pi0;
        p4D0Bpi0 = p4D0B+p4pi0;
        const double pdf = GetPdf_DstD( p4D0, p4pi0, p4D0B, X_mass, Dst0_mass, Dst0_width );
        if (pdf > wiggle*pdf_max){
          std::cout << "ERROR: PDF above 'wiggle' * the determined maximum. Consider increasing 'wiggle'." << std::endl;
          std::cout << " wiggle: " << wiggle << std::endl;
          std::cout << " pdf_max " << pdf_max << std::endl;
          std::cout << " pdf " << pdf << std::endl;
          std::cout << pdf << " > " << wiggle*pdf_max << std::endl;
          exit(1);
        }
        if( height < pdf ){
          // accept
          break;
        }
      }
      hdp->Fill(p4D0pi0.M2(), p4D0Bpi0.M2());
    }
  }
  std::cout << nevents << " events generated" << std::endl;
  printf("Acceptance efficiency: %.2f%% (%u / %llu trials) in %.2fs\n",
         100.0 * nevents / ntrials, nevents, ntrials, (double)(clock() - tStart)/CLOCKS_PER_SEC);

  TCanvas* const canvas = new TCanvas("canvas", "", 600, 600);
  canvas->SetLeftMargin(0.15);
  canvas->SetBottomMargin(0.10);
  canvas->SetRightMargin(0.16);

  hdp_plotAmp->GetXaxis()->SetTitle("m^{2}_{D^{0}#pi^{0}}");
  hdp_plotAmp->GetYaxis()->SetTitle("m^{2}_{#bar{D^{0}}#pi^{0}}");
  hdp_plotAmp->Draw("COLZ");

  canvas->Update();

  TPaveStats *stat_canvas = (TPaveStats*)(hdp_plotAmp->FindObject("stats"));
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

  canvas->Print("qft_phsp_pdf.pdf");

  TCanvas* const canvas2 = new TCanvas("canvas2", "", 600, 600);
  canvas2->SetLeftMargin(0.15);
  canvas2->SetBottomMargin(0.10);
  canvas2->SetRightMargin(0.16);

  hdp->GetXaxis()->SetTitle("m^{2}_{D^{0}#pi^{0}}");
  hdp->GetYaxis()->SetTitle("m^{2}_{#bar{D^{0}}#pi^{0}}");
  hdp->Draw("COLZ");

  canvas2->Update();

  TPaveStats *stat_canvas2 = (TPaveStats*)(hdp->FindObject("stats"));
  if (stat_canvas2) {
      // std::cout << " OLD X1NDC: " << stat_canvas2->GetX1NDC() << " X2NDC: " << stat_canvas2->GetX2NDC() ;
      // std::cout << " Y1NDC: " << stat_canvas2->GetY1NDC() << " Y2NDC: " << stat_canvas2->GetY2NDC() << std::endl;
      stat_canvas2->SetX1NDC(0.20); stat_canvas2->SetX2NDC(0.30);
      stat_canvas2->SetY1NDC(0.75); stat_canvas2->SetY2NDC(0.85);
      // std::cout << " NEW X1NDC: " << stat_canvas2->GetX1NDC() << " X2NDC: " << stat_canvas2->GetX2NDC() ;
      // std::cout << " Y1NDC: " << stat_canvas2->GetY1NDC() << " Y2NDC: " << stat_canvas2->GetY2NDC() << std::endl;
      stat_canvas2->Draw();
  }
  else {
      std::cerr << "No stats box found!\n";
  }

  canvas2->Print("qft_phsp_ev.pdf");

  // Note: Because the 43 keV D*0 width is comparable to a single bin
  // (Delta m^2 ~ 1.7e-4 GeV^2 vs. bin width 1.33e-4 GeV^2), the flat-phase-space
  // loop (qft_phsp_pdf_log.pdf) has high variance along the narrow bands,
  // whereas qft_phsp_ev_log.pdf concentrates statistics on the peaks via
  // importance sampling. Use qft_phsp_ev_log.pdf as the primary reference plot
  // against EvtGen.
  const char* logTitle =
      "X(3872) #rightarrow D^{0} #bar{D^{0}} #pi^{0};"
      "m^{2}_{D^{0}#pi^{0}} (GeV^{2}/c^{4});"
      "m^{2}_{#bar{D^{0}}#pi^{0}} (GeV^{2}/c^{4})";
  DrawLogViridisDark(hdp_plotAmp, "canvasLogPdf", logTitle, "qft_phsp_pdf_log.pdf", 3.999, 4.0285, 3.999, 4.0285, 6.0);
  DrawLogViridisDark(hdp, "canvasLogEv", logTitle, "qft_phsp_ev_log.pdf", 3.999, 4.0285, 3.999, 4.0285, 6.0);

  //exit(1); // Not sure why this is here

  return int_phsp;
}

void generate_flat_event( TGenPhaseSpace& generator )
{
  const double wtMax = generator.GetWtMax();
  while(true){
    const double weight = generator.Generate();
    if( gRandom->Uniform(wtMax) < weight )
      break;
  }
}
