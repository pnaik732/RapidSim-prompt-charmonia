//--------------------------------------------------------------------------
//
// Environment:
//  This software is part of the EvtGen package. If you use all or part
//  of it, please give an appropriate acknowledgment.
//
// Copyright Information: See EvtGen/COPYRIGHT
//
// Module: EvtXtoD0D0Bpi0.cc
//
// Description: Routine to implement chi_{c1}(3872) -> D0 pi0 anti-D0
//               with C = +1 correlated D*0 anti-D0 and D0 anti-D*0 components
//               AND
//               *optionally* accounts for the C = +1 D0 anti-D0 and anti-D0 D0 correlation
//               as in Eq. (2.16) of arXiv:2102.07729
//               (This has no effect on the Dalitz plot, as expected. Default is off.)
//
//              Subsequent D0 and antiD0 decays are oblivious to the quantum correlations
//               (also as expected, since EvtGen does not know Kspi0 is CP- and KK is CP+)
//
//              chi_{c1}(3872) was formerly known as X(3872)
//               In evt.pdl known as X_1(3872)
//
//              This model includes two resonant components:
//               X(3872) -> (D0 pi0)_D*0 anti-D0
//               X(3872) -> D0 (pi0 anti-D0)_anti-D*0
//              Because C(X(3872)) = +1 and C(pi0) = +1, the strong-decay amplitude
//               must be symmetric under D0 <-> anti-D0 exchange to conserve C-parity.
//              We define the D*0 / anti-D*0 decay four-momentum difference vectors as:
//                const EvtVector4R q4_D0pi0     = p4_D0     - p4_pi0;
//                const EvtVector4R q4_pi0antiD0 = p4_antiD0 - p4_pi0;
//              With this convention, the two resonant components map directly into each
//               other under D0 <-> anti-D0, so their relative phase must be 0 radians (+1).
//
//              We currently ignore non-resonant D0 pi0 anti-D0
//              Its fraction is limited to ~25% by the PDG
//              (Also, we'd have to figure out what to contract with the "eps" to properly handle spin)
//
//              Testing performed with these parameters in evt.pdl
//              You may wish to modernize these parameters
//              *X(3872) width from PDG 2018 upper limit
//              add  p Particle  X_1(3872)                    9920443  3.8716900e+00  1.2000000e-03  0.0000000e+00     0     2  0.0000000e+00    9920443
//              *D*0 width estimate from Voloshin 2003 paper
//              add  p Particle  anti-D*0                        -423  2.0068500e+00  4.3000000e-05  0.0000000e+00     0     2  0.0000000e+00       -423
//              add  p Particle  D*0                              423  2.0068500e+00  4.3000000e-05  0.0000000e+00     0     2  0.0000000e+00        423
//              * PDG 2018 (but lifetimes / widths unchanged from EvtGen)
//              add  p Particle  anti-D0                         -421  1.8648300e+00  0.0000000e+00  0.0000000e+00     0     0  1.2294489e-01       -421
//              add  p Particle  D0                               421  1.8648300e+00  0.0000000e+00  0.0000000e+00     0     0  1.2294489e-01        421
//              add  p Particle  pi0                              111  1.3497700e-01  7.7300000e-09  0.0000000e+00     0     0  0.0000000e+00        111
//
//              This model could be modified for similar 1++ -> 0- 0-+ 0- decays, 
//               where the numbers and signs are JP(C). 
//              (This model could also be potentially modified to study
//               general 1+ -> 0- 0- 0- decays e.g. a1+ -> K+ K- pi+)
//
// Modification history:
//
// Paras Naik    2 August 2018
//  Module created with assistance from Jeremy Dalseno
//
// Paras Naik    9 March 2023
//  First version of module finalized on or before this date
//
// Paras Naik    7 December 2026
//  Fixed C-parity bug: switched q4_ to charge-conjugate ordering (heavy meson minus pi0)
//  (and removed spatial 3-momentum negation from p4_*_swap) so the amplitude has C = +1.
//
// Paras Naik    12 December 2026
//  Final amplitude now has invariant normalisation independent of swap_ON setting
//  (with D0antiDst0_ON = 1). Added a dynamic analytical initProbMax() with an
//  initProbMax_ON toggle.
//
// Paras Naik    13 December 2026
//  Performance optimizations: cached invariant parameters in init(), skipped unused
//  D-wave/S-wave tensor algebra when ad/as == 0, skipped the D0 anti-D*0 branch when
//  D0antiDst0_ON == 0, eliminated duplicate Breakup()/BarrierHQ() evaluations, and
//  simplified Gamma()/L2().
//
//  Added optional 2-channel D*0/anti-D*0 Breit-Wigner + symmetric flat-floor importance
//  sampling (bwImportanceSampling_ON = 1) via EvtDecayAmp::setWeight(), with cached
//  per-M_X normalization (computeBWRatioMax()) so prob / weight <= pol_max uniformly
//  across the X(3872) lineshape in initProbMax().
//
//  Refactored amplitude evaluation out of decay() into public computeAmplitudes()
//  (with optional suppressPrint flag) and added read-only mass, polarization, and
//  getDalitzLimits() accessors so external code can evaluate the exact model PDF.
//
//------------------------------------------------------------------------

#include <math.h>
#include <algorithm>

#include "EvtGenBase/EvtGenKine.hh"
#include "EvtGenBase/EvtParticle.hh"
#include "EvtGenBase/EvtPatches.hh"
#include "EvtGenBase/EvtPDL.hh"
#include "EvtGenBase/EvtRandom.hh"
#include "EvtGenBase/EvtReport.hh"
#include "EvtGenBase/EvtConst.hh"
#include "EvtGenBase/EvtVector3R.hh"
#include "EvtGenBase/EvtVector4R.hh"
#include "EvtGenBase/EvtVector4C.hh"
#include "EvtGenBase/EvtTensor4C.hh"
#include "EvtGenBase/EvtDecayAmp.hh"

#include "EvtGenModels/EvtXtoD0D0Bpi0.hh"

void EvtXtoD0D0Bpi0::init()
{
  // Count events generated; we will only print full details for
  // the first nPrintEvt events. (nPrintEvt defined in corresponding .hh file)
  nEvt = 0;
  std::cout << "   \n   *** Printing full Details for first "<< nPrintEvt <<" events" << std::endl;

  // EvtXtoD0D0Bpi0 takes 6+3 = 9 arguments.
  // The 6 are the magnitude and phase (in radians) of the S, P, and D wave.
  // Note for this 1++ -> 0- 0-+ 0- decay the P wave must be 0
  // due to parity conservation in strong decay.
  // This is checked below.
  // The 3 are the fractions which are polarized along eps(0), eps(1), and eps(2)
  // The sum of these fractions needs to add up to 3. (Unpolarized = 1, 1, 1)
  // Keep these at 1, 1, 1 if X_1(3872) comes from a parent decay (e.g. B -> X K)
  // so EvtGen's spin-density matrix handles the polarization without double-counting.
  checkNArg(9);

  // The chi_c1(3872) will have 3 daughters, in the order D0, pi0, anti-D0
  checkNDaug(3); 

  // Establish parent chi_c1(3872) ID (defined X hereafter) matches "X_1(3872)"
  // Would need to adapt if different parent desired
  const EvtId X = getParentId();
  if (X != EvtPDL::getId("X_1(3872)"))
  {
    EvtGenReport(EVTGEN_ERROR,"EvtGen") << "EvtXtoD0D0Bpi0: There is an issue, the parent must be X_1(3872)" << std::endl;
    assert(0);
  }
  
  // Spin-1 pseudovector parent
  checkSpinParent(EvtSpinType::VECTOR);  

  // Daughter types and ordering check
  // We expect three Spin-0 pseudoscalar daughters, in the order D0, pi0, anti-D0
  checkSpinDaughter(0,EvtSpinType::SCALAR);   
  checkSpinDaughter(1,EvtSpinType::SCALAR);
  checkSpinDaughter(2,EvtSpinType::SCALAR);
  const EvtId d1 = getDaug(0);
  const EvtId d2 = getDaug(1);
  const EvtId d3 = getDaug(2);
  if( !(d1 == EvtPDL::getId("D0") &&
        d2 == EvtPDL::getId("pi0") &&
        d3 == EvtPDL::getId("anti-D0")) )
  {
    EvtGenReport(EVTGEN_ERROR,"EvtGen") 
	<< "EvtXtoD0D0Bpi0: Daughter sequence should be D0, pi0, anti-D0" << std::endl;
    assert(0);
  }
  
  // swap_ON = 1 implements the full doubly-correlated Eq. (2.16) amplitude,
  // which requires both intermediate resonances (D0antiDst0_ON = 1).
  if (D0antiDst0_ON == 0 && swap_ON != 0)
  {
	EvtGenReport(EVTGEN_ERROR,"EvtGen")
    << "EvtXtoD0D0Bpi0: swap_ON = 1 requires D0antiDst0_ON = 1" << std::endl;
    assert(0);
  }
  
  // Protect against P-WAVE nonzero [P-WAVE must be zero for 1++ -> 0- 0-+ 0- decays]
  if (getArg(2) != 0.0)
  {
	EvtGenReport(EVTGEN_ERROR,"EvtGen") << "In EvtXtoD0D0Bpi0.cc" << std::endl;
    EvtGenReport(EVTGEN_ERROR,"EvtGen") << "Note, P wave not possible due to conservation of parity in strong decays!" << std::endl;
    ::abort();
  }
    
  // Polarisation fractions must be positive
  if (getArg(6) < 0.0 || getArg(7) < 0.0 || getArg(8) < 0.0)
  {
	EvtGenReport(EVTGEN_ERROR,"EvtGen")
		 << "EvtXtoD0D0Bpi0: polarisation fractions pol0, pol1, pol2 must be >= 0" << std::endl;
	assert(0);
  }

  // Cache wave parameters, polarization weights, particle masses/widths, and normalizations
  const double mag_as = getArg(0);
  const double phi_as = getArg(1);
  const double mag_ap = getArg(2);
  const double phi_ap = getArg(3);
  const double mag_ad = getArg(4);
  const double phi_ad = getArg(5);

  _as = EvtComplex(mag_as * cos(phi_as), mag_as * sin(phi_as)); // S-WAVE
  _ap = EvtComplex(mag_ap * cos(phi_ap), mag_ap * sin(phi_ap)); // P-WAVE (verified zero above)
  _ad = EvtComplex(mag_ad * cos(phi_ad), mag_ad * sin(phi_ad)); // D-WAVE
  _hasS = (mag_as != 0.0);
  _hasD = (mag_ad != 0.0);

  _pol0 = getArg(6);
  _pol1 = getArg(7);
  _pol2 = getArg(8);
  _sqrtPol0 = (_pol0 > 0.00000001) ? sqrt(_pol0) : 0.0;
  _sqrtPol1 = (_pol1 > 0.00000001) ? sqrt(_pol1) : 0.0;
  _sqrtPol2 = (_pol2 > 0.00000001) ? sqrt(_pol2) : 0.0;

  _M_X      = EvtPDL::getMeanMass(X);
  _M_D0     = EvtPDL::getMeanMass(d1);
  _M_pi0    = EvtPDL::getMeanMass(d2);
  _M_antiD0 = EvtPDL::getMeanMass(d3);

  const EvtId id_Dst0     = EvtPDL::getId("D*0");
  const EvtId id_antiDst0 = EvtPDL::getId("anti-D*0");
  _M_Dst0      = EvtPDL::getMeanMass(id_Dst0);
  _M_antiDst0  = EvtPDL::getMeanMass(id_antiDst0);
  _M2_Dst0     = _M_Dst0 * _M_Dst0;
  _M2_antiDst0 = _M_antiDst0 * _M_antiDst0;
  _G_Dst0      = EvtPDL::getWidth(id_Dst0);
  _G_antiDst0  = EvtPDL::getWidth(id_antiDst0);

  // Suppress per-call debug output while caching constant pole breakup momenta/barriers
  nEvt = nPrintEvt + 1;
  _q0_Dst0        = Breakup(_M_Dst0,     _M_D0,  _M_pi0);
  _q0_antiDst0    = Breakup(_M_antiDst0, _M_pi0, _M_antiD0);
  _B1_R0_Dst0     = BarrierHQ(1, r_Dst, _q0_Dst0);
  _B1_R0_antiDst0 = BarrierHQ(1, r_Dst, _q0_antiDst0);
  nEvt = 0;

  _res_norm        = (D0antiDst0_ON != 0) ? (1.0 / sqrt(2.0)) : 1.0;
  _swap_norm       = (swap_ON != 0)       ? (1.0 / sqrt(2.0)) : 1.0;
  _double_sym_norm = (D0antiDst0_ON != 0 && swap_ON != 0) ? (1.0 / sqrt(2.0)) : 1.0;

  _last_bw_M = -1.0;
  _last_bw_m1 = -1.0;
  _last_bw_m2 = -1.0;
  _last_bw_m3 = -1.0;
  _last_bw_ratio_max = 1.0;
}

void EvtXtoD0D0Bpi0::initProbMax()
{
  if (initProbMax_ON == 0)
  {
	EvtDecayBase::initProbMax();
	return;
  }	

  // Temporarily suppress per-event debug output from Breakup/BarrierHQ/Gamma during the scan
  const unsigned long int saved_nEvt = nEvt;
  nEvt = nPrintEvt + 1;

  // Polarization weights from DECAY.DEC and resonance widths from evt.pdl
  const double pol_max    = std::max(getArg(6), std::max(getArg(7), getArg(8)));
  const double G_Dst0     = EvtPDL::getWidth(EvtPDL::getId("D*0"));
  const double G_antiDst0 = EvtPDL::getWidth(EvtPDL::getId("anti-D*0"));

  const double safety = 1.25;
  if (bwImportanceSampling_ON != 0 && G_Dst0 > 0.0 && (D0antiDst0_ON == 0 || G_antiDst0 > 0.0))
  {
	// initializeBWPhaseSpace() multiplies w by the per-M_X bound _last_bw_ratio_max so that
    // prob / weight <= pol_max uniformly across the entire M_X lineshape (both S-wave and D-wave).
    double probMax = safety * pol_max;
    if (probMax <= 0.0) probMax = 1.0;

    nEvt = saved_nEvt;

    std::cout << "EvtXtoD0D0Bpi0::initProbMax(): bwImportanceSampling_ON = " << bwImportanceSampling_ON
    		<< ", setting probMax = " << probMax << std::endl;
    setProbMax(probMax);
    return;
  }

  // Flat-PHSP probMax bound (only reached if bwImportanceSampling_ON == 0 or a D*0 width is 0):
  // Read wave magnitudes and particle masses from DECAY.DEC / evt.pdl for the raw |M|^2 scan.
  const double mag_as = fabs(getArg(0));
  const double mag_ad = fabs(getArg(4));

  const EvtId parentId  = getParentId();
  const double M_X_mean = EvtPDL::getMeanMass(parentId);
  // Note (flat PHSP only): Evaluating the bound at M_X_max is tight for S-wave and fixed-mass
  // (Gamma_X = 0) D-wave, but for pure D-wave (as = 0, ad != 0) with finite Gamma_X, |M_D|^2 ~ q_X^4
  // grows steeply on the high-mass tail; tighten maxRange in evt.pdl or tune probMax manually in
  // that case so nominal-mass events do not hit EvtGen's max-trial limit.
  const double M_X_max  = std::max(M_X_mean, EvtPDL::getMaxMass(parentId));

  const double M_D0     = EvtPDL::getMeanMass(EvtPDL::getId("D0"));
  const double M_pi0    = EvtPDL::getMeanMass(EvtPDL::getId("pi0"));
  const double M_antiD0 = EvtPDL::getMeanMass(EvtPDL::getId("anti-D0"));
  const double M_Dst0   = EvtPDL::getMeanMass(EvtPDL::getId("D*0"));

  const double m12_min = M_D0 + M_pi0;
  const double m12_max = M_X_max - M_antiD0;
  const double q0_R    = (M_Dst0 > m12_min) ? Breakup(M_Dst0, M_D0, M_pi0) : 0.0;

  // Rigorous upper bound on the single-branch 3-vector amplitude |A1(M_X_max, m12)|:
  // - |L1| <= 2 * gamma12 * q_R, and |L2 . L1| <= (8/3) * q_X^2 * |L1| in the X rest frame
  // - gamma12, q_X, and q_X^2 * B2(q_X) are all monotonically increasing in m_X,
  //   so evaluating at M_X_max bounds the entire m_X lineshape
  // - |as * S + ad * D| <= |as|*|S| + |ad|*|D| covers any relative S/D phase
  auto evalBranchBound = [&](double m12) -> double {
    if (m12 <= m12_min || m12 >= m12_max || q0_R <= 0.0) return 0.0;

    const double q_R = Breakup(m12, M_D0, M_pi0);
    const double q_X = Breakup(M_X_max, m12, M_antiD0);

    const double E12     = (M_X_max * M_X_max + m12 * m12 - M_antiD0 * M_antiD0) / (2.0 * M_X_max);
    const double gamma12 = E12 / m12;

    const double B0_X  = BarrierHQ(0, r_X, q_X);
    const double B2_X  = BarrierHQ(2, r_X, q_X);
    const double B1_R  = BarrierHQ(1, r_Dst, q_R);
    const double B1_RN = BarrierHQ(1, r_Dst, q_R, q0_R);

    const double Gamma_m = Gamma(G_Dst0, m12, M_Dst0, q_R, q0_R, B1_RN, 1);
    const double dm2     = M_Dst0 * M_Dst0 - m12 * m12;
    const double mG      = M_Dst0 * Gamma_m;
    const double denom2  = dm2 * dm2 + mG * mG;
    if (denom2 <= 0.0) return 0.0;
    const double bw_mag  = 1.0 / sqrt(denom2);

    const double wave_bound = mag_as * B0_X + (8.0 / 3.0) * mag_ad * q_X * q_X * B2_X;
    return wave_bound * (2.0 * gamma12 * q_R) * B1_R * bw_mag;
  };

  double amp1_max = 0.0;

  auto evalScanPoint = [&](double m12) {
    const double a1 = evalBranchBound(m12);
    amp1_max = std::max(amp1_max, a1);
  };

  if (m12_max > m12_min)
  {
    // 1) Coarse scan over the full allowed m(D0 pi0) range (catches off-pole D-wave peaks if G_X = 0)
    const int nFull = 500;
    const double eps = 1.0e-9 * (m12_max - m12_min);
    for (int i = 0; i <= nFull; ++i)
    {
      const double m12 = (m12_min + eps) + (m12_max - m12_min - 2.0 * eps) * (double(i) / nFull);
      evalScanPoint(m12);
    }

    // 2) Dense scan within +/-20*Gamma around the narrow D*0 pole (step = 0.1*Gamma, includes exact pole)
    if (G_Dst0 > 0.0)
    {
      for (int k = -200; k <= 200; ++k)
      {
        const double m12 = M_Dst0 + 0.1 * G_Dst0 * k;
        evalScanPoint(m12);
      }
    }
  }

  // Combine branches:
  // - D0antiDst0_ON = 1 (swap_ON = 0 or 1): |(A1 + A2)/sqrt(2)|^2 <= 2 * amp1_max^2
  // - D0antiDst0_ON = 0 (swap_ON = 0):      |A1|^2 <= amp1_max^2
  const double sym_scale = (D0antiDst0_ON != 0) ? 2.0 : 1.0;

  // Note: pol_max * sym_scale * amp1_max^2 safely bounds both unpolarized prompt X_1(3872)
  // and polarized X_1(3872) from parent decays (e.g. B -> X K, where Tr(rho) = 1).
  // For strictly unpolarized prompt-only production (Tr(rho) = 3), EvtGen's normalizedProb()
  // divides by 3, so this bound carries an extra ~3x acceptance margin that can be reduced
  // by future users if maximum CPU speed is needed.
  double probMax = safety * pol_max * sym_scale * amp1_max * amp1_max;
  if (probMax <= 0.0) probMax = 1.0;

  nEvt = saved_nEvt;

  std::cout << "EvtXtoD0D0Bpi0::initProbMax(): bwImportanceSampling_ON = " << bwImportanceSampling_ON
            << ", setting probMax = " << probMax << std::endl;
  setProbMax(probMax);
}

void EvtXtoD0D0Bpi0::decay( EvtParticle *X )
{
  // Updated 2026 December 7:
  // Constructs the C = +1 amplitude for X(3872) -> D0 anti-D0 pi0 following Eq. (2.16) of arXiv:2102.07729.
  // The "unswapped" term evaluates < D0 pi0 anti-D0 | X > (total_k), and the 
  // "_swap" term evaluates < anti-D0 pi0 D0 | X > (total_k_swap) via a pure 
  // D0 <-> anti-D0 flavor/four-momentum swap in the X rest frame (without negating spatial 3-momenta). 
  // All _swap terms below are related to this latter amplitude.
  //
  // Optionality of swap_ON (= 0 vs. = 1):
  // - Because total_k since 2026 December 7 uses charge-conjugate q4_ differences (heavy meson minus pi0),
  //   total_k is intrinsically symmetric under D0 <-> anti-D0 (C = +1), and total_k_swap == +total_k.
  // - Using the full Eq. (2.16) expression (swap_ON = 1) vs. the < D0 pi0 anti-D0 | X > amplitude alone (swap_ON = 0)
  //   is therefore optional (for the physical model, D0antiDst0_ON = 1): each active superposition carries its own
  //   1/sqrt(2) normalization, and Finalize removes the redundant sqrt(2) factor when swap_ON = 1 so both settings
  //   pass the exact same raw amplitude total_k = (A1 + A2)/sqrt(2) to vertex() and share one initProbMax() scale.
  //
  // Effect of all 2026 December 7 changes (before vs. after):
  // - Before 2026 December 7:
  //   1) Cyclic q4_pi0antiD0 (p4_pi0 - p4_antiD0) made total_k odd under pure D0 <-> anti-D0 (C = -1)
  //      when the D*0 anti-D0 and D0 anti-D*0 branches were added with a + sign.
  //   2) p4_*_swap negated spatial 3-momenta (px, py, pz -> -px, -py, -pz), acting as a CP-like
  //      flip rather than pure C. That multiplied (-1)_C * (-1)_P = +1, so total_k_swap == +total_k
  //      still held and swap_ON = 0 vs. swap_ON = 1 produced the same distributions—masking the
  //      fact that both settings were generating an unphysical C = -1 Dalitz distribution.
  // - After 2026 December 7:
  //   1) Charge-conjugate q4_ ordering (p4_antiD0 - p4_pi0, and resonance minus spectator in q4_X)
  //      gives total_k the physical C = +1 symmetry.
  //   2) Pure D0 <-> anti-D0 swap in p4_*_swap (no spatial 3-momentum negation) gives total_k_swap == +total_k,
  //      so both swap_ON = 1 and swap_ON = 0 now generate the physical C = +1 distribution.
  //
  // Note on reproducing old (pre-2026 December 7) Dalitz plots:
  // - You must revert BOTH q4_pi0antiD0 (and q4_pi0antiD0_swap) AND p4_*_swap together
  //   (or revert q4_pi0antiD0 with swap_ON = 0). Reverting only q4_pi0antiD0 while keeping
  //   the new p4_*_swap and swap_ON = 1 will make total_k and total_k_swap cancel to zero.
	
  // Increment nEvt
  nEvt++;
  if (nEvt <= nPrintEvt) std::cout << "\n   ***Details for Event #" << nEvt << "\n" << std::endl;

  // Generate 4-vectors in phase space (either 2-channel BW importance sampling or flat 3-body PHSP)
  if (bwImportanceSampling_ON != 0)
  {
    initializeBWPhaseSpace( X );
  }
  else
  {
    X->initializePhaseSpace( getNDaug(), getDaugs() );
  }

  const double m_X = X->mass();

  // Get Daughters
  const EvtParticle *D0     = X->getDaug(0);
  const EvtParticle *pi0    = X->getDaug(1);
  const EvtParticle *antiD0 = X->getDaug(2);

  // Daughter 4-momenta
  const EvtVector4R p4_D0     = D0->getP4(); // i.e. D0 P4 in X rest frame
  const EvtVector4R p4_pi0    = pi0->getP4(); // i.e. pi0 P4 in X rest frame
  const EvtVector4R p4_antiD0 = antiD0->getP4(); // i.e. antiD0 P4 in X rest frame

  // Cache the 3 spin-1 polarization basis vectors of X once per trial
  const EvtVector4C eps0 = X->eps(0);
  const EvtVector4C eps1 = X->eps(1);
  const EvtVector4C eps2 = X->eps(2);

  EvtComplex amp_0(0.0, 0.0), amp_1(0.0, 0.0), amp_2(0.0, 0.0);
  computeAmplitudes(m_X, p4_D0, p4_pi0, p4_antiD0, eps0, eps1, eps2, amp_0, amp_1, amp_2, false);

  if (_pol0 > 0.00000001) vertex(0, _sqrtPol0 * amp_0 );
  if (_pol1 > 0.00000001) vertex(1, _sqrtPol1 * amp_1 );
  if (_pol2 > 0.00000001) vertex(2, _sqrtPol2 * amp_2 );  
}

void EvtXtoD0D0Bpi0::computeAmplitudes( const double m_X,
                                         const EvtVector4R& p4_D0,
                                         const EvtVector4R& p4_pi0,
                                         const EvtVector4R& p4_antiD0,
                                         const EvtVector4C& eps0,
                                         const EvtVector4C& eps1,
                                         const EvtVector4C& eps2,
                                         EvtComplex& amp_0,
                                         EvtComplex& amp_1,
                                         EvtComplex& amp_2,
                                         const bool suppressPrint )
{
  const unsigned long int saved_nEvt = nEvt;
  if (suppressPrint) nEvt = nPrintEvt + 1;

  // Input parameters (see "EvtXtoD0D0Bpi0 takes 6+3" comment, above; cached once in init())
  const EvtComplex& as = _as; // S-WAVE
  const EvtComplex& ap = _ap; // P-WAVE [must be zero for 1++ -> 0- 0-+ 0- decays]
  const EvtComplex& ad = _ad; // D-WAVE
  if (nEvt <= nPrintEvt) std::cout << "as: " << as << "  ap (must be zero): " << ap << "  ad: " << ad << std::endl;

  // Parent mean mass
  const double M_X = _M_X;
  if (nEvt <= nPrintEvt) std::cout <<  "M_X "  << M_X ;
  // Parent 4-momentum
  // const EvtVector4R p4_X = X->getP4();
  const EvtVector4R p4_X(m_X,0.0,0.0,0.0); // we want everything in the X rest frame
  if (nEvt <= nPrintEvt) std::cout <<  ", X->mass() "  << m_X << std::endl ;

  // Define i_ = i
  const EvtComplex i_(0.0,1.0);
  
  // Daughter mean mass (cached in init())
  const double M_D0     = _M_D0;
  const double M_pi0    = _M_pi0;
  const double M_antiD0 = _M_antiD0;
  if (nEvt <= nPrintEvt) 
  {
    std::cout << " M_D0 "       << M_D0 ;
    std::cout << " M_pi0 "      << M_pi0 ;
    std::cout << " M_antiD0 "   << M_antiD0 ;
  }

  // Resonance mean mass (cached in init())
  const double M_Dst0     = _M_Dst0;
  const double M_antiDst0 = _M_antiDst0;
  if (nEvt <= nPrintEvt) 
  {
    std::cout << " M_Dst0 "     << M_Dst0 ;
    std::cout << " M_antiDst0 " << M_antiDst0 << std::endl;
  }

  // Resonance width (cached in init())
  const double G_Dst0     = _G_Dst0;
  const double G_antiDst0 = _G_antiDst0;
  if (nEvt <= nPrintEvt) 
  {
    std::cout << " G_Dst0 "     << G_Dst0 ;
    std::cout << " G_antiDst0 " << G_antiDst0 << std::endl;
  }

  // Resonance daughters' four-momentum sum
  const EvtVector4R p4_D0pi0     = p4_D0 + p4_pi0;
  const EvtVector4R p4_pi0antiD0 = (D0antiDst0_ON != 0) ? (p4_pi0 + p4_antiD0) : EvtVector4R();

  // Resonance daughters' four-momentum difference
  // Updated 2026 December 7:
  // Use charge-conjugate momentum differences (heavy meson minus pi0, and resonance minus
  // spectator) rather than cyclic ordering (p1 - p2, p2 - p3). Under D0 <-> anti-D0, the
  // D*0 and anti-D*0 terms then map directly into each other (+1), so adding them gives C = +1.
  // (The old cyclic q4_pi0antiD0 gave C = -1 when summed with +; q4_X_D0antiDst0 only
  // differs by a sign that squares out in L2.)
  const EvtVector4R q4_D0pi0     = p4_D0 - p4_pi0;
  const EvtVector4R q4_pi0antiD0 = (D0antiDst0_ON != 0) ? (p4_antiD0 - p4_pi0) : EvtVector4R();
  // Before 2026 December 7 this was the old cyclic (unphysical C = -1 when summed with +): 
  //                               p4_pi0 - p4_antiD0

  // Resonance daughters' invariant mass squared and invariant mass
  const double s_D0pi0     = (p4_D0pi0).mass2();
  const double s_pi0antiD0 = (D0antiDst0_ON != 0) ? (p4_pi0antiD0).mass2() : 0.0;

  const double m_D0pi0     = (s_D0pi0 > 0.0) ? sqrt(s_D0pi0) : 0.0;
  const double m_pi0antiD0 = (D0antiDst0_ON != 0 && s_pi0antiD0 > 0.0) ? sqrt(s_pi0antiD0) : 0.0;
  
  // q4_X_  (only needed when D-wave is enabled; Before 2026 December 7, old version (no effect since L2 is quadratic in q4_X): p4_D0 - p4_pi0antiD0)
  const EvtVector4R q4_X_Dst0antiD0 = _hasD ? (p4_D0pi0 - p4_antiD0) : EvtVector4R();
  const EvtVector4R q4_X_D0antiDst0 = (_hasD && D0antiDst0_ON != 0) ? (p4_pi0antiD0 - p4_D0) : EvtVector4R();

  // Calculate X barrier factor for S and D wave
  // [using different methods; only one is selected, see below]

  // Old options
  //  double Dst0antiD0_BarrierX_S_BLN = Barrier(0,r_X,Breakup(p4_X.mass(),m_D0pi0,M_antiD0),Breakup(M_X,m_D0pi0,M_antiD0));
  //  double D0antiDst0_BarrierX_S_BLN = Barrier(0,r_X,Breakup(p4_X.mass(),M_D0,m_pi0antiD0),Breakup(M_X,M_D0,m_pi0antiD0));
  //  double Dst0antiD0_BarrierX_S_BL = Barrier(0,r_X,Breakup(p4_X.mass(),m_D0pi0,M_antiD0));
  //  double D0antiDst0_BarrierX_S_BL = Barrier(0,r_X,Breakup(p4_X.mass(),M_D0,m_pi0antiD0));

  // L = 0 von Hippel-Quigg barrier factor B_0(q) = 1.0 identically (skips unused Breakup(m_X, ...) call)
  const double Dst0antiD0_BarrierX_S_BLHQ = 1.0;
  const double D0antiDst0_BarrierX_S_BLHQ = 1.0;

  // Unused new option
  //  double Dst0antiD0_BarrierX_S_BLHQN = BarrierHQ(0,r_X,Breakup(p4_X.mass(),m_D0pi0,M_antiD0),Breakup(M_X,m_D0pi0,M_antiD0));
  //  double D0antiDst0_BarrierX_S_BLHQN = BarrierHQ(0,r_X,Breakup(p4_X.mass(),M_D0,m_pi0antiD0),Breakup(M_X,M_D0,m_pi0antiD0));
  
  // Old options
  //  double Dst0antiD0_BarrierX_D_BLN = Barrier(2,r_X,Breakup(p4_X.mass(),m_D0pi0,M_antiD0),Breakup(M_X,m_D0pi0,M_antiD0));
  //  double D0antiDst0_BarrierX_D_BLN = Barrier(2,r_X,Breakup(p4_X.mass(),M_D0,m_pi0antiD0),Breakup(M_X,M_D0,m_pi0antiD0));
  //  double Dst0antiD0_BarrierX_D_BL = Barrier(2,r_X,Breakup(p4_X.mass(),m_D0pi0,M_antiD0));
  //  double D0antiDst0_BarrierX_D_BL = Barrier(2,r_X,Breakup(p4_X.mass(),M_D0,m_pi0antiD0));

  double Dst0antiD0_BarrierX_D_BLHQ = 0.0;
  double D0antiDst0_BarrierX_D_BLHQ = 0.0;
  if (_hasD)
  {
    Dst0antiD0_BarrierX_D_BLHQ = BarrierHQ(2, r_X, Breakup(m_X, m_D0pi0, M_antiD0));
    if (D0antiDst0_ON != 0)
    {
      D0antiDst0_BarrierX_D_BLHQ = BarrierHQ(2, r_X, Breakup(m_X, M_D0, m_pi0antiD0));
    }
  }

  // Unused new option
  //  double Dst0antiD0_BarrierX_D_BLHQN = BarrierHQ(2,r_X,Breakup(p4_X.mass(),m_D0pi0,M_antiD0),Breakup(M_X,m_D0pi0,M_antiD0));
  //  double D0antiDst0_BarrierX_D_BLHQN = BarrierHQ(2,r_X,Breakup(p4_X.mass(),M_D0,m_pi0antiD0),Breakup(M_X,M_D0,m_pi0antiD0));

  // Calculate resonance R barrier factor
  // [using different methods]

  // Old options
  //  double Dst0antiD0_BarrierR_BLN = Barrier(1,r_Dst,Breakup(m_D0pi0,M_D0,M_pi0)        ,Breakup(M_Dst0,M_D0,M_pi0)        );
  //  double D0antiDst0_BarrierR_BLN = Barrier(1,r_Dst,Breakup(m_pi0antiD0,M_pi0,M_antiD0),Breakup(M_antiDst0,M_pi0,M_antiD0));
  //  double Dst0antiD0_BarrierR_BL = Barrier(1,r_Dst,Breakup(m_D0pi0,M_D0,M_pi0)        );
  //  double D0antiDst0_BarrierR_BL = Barrier(1,r_Dst,Breakup(m_pi0antiD0,M_pi0,M_antiD0));

  const double q_D0pi0     = Breakup(m_D0pi0, M_D0, M_pi0);
  const double q_pi0antiD0 = (D0antiDst0_ON != 0) ? Breakup(m_pi0antiD0, M_pi0, M_antiD0) : 0.0;

  const double Dst0antiD0_BarrierR_BLHQ = BarrierHQ(1, r_Dst, q_D0pi0);
  const double D0antiDst0_BarrierR_BLHQ = (D0antiDst0_ON != 0) ? BarrierHQ(1, r_Dst, q_pi0antiD0) : 0.0;

  const double Dst0antiD0_BarrierR_BLHQN = Dst0antiD0_BarrierR_BLHQ / _B1_R0_Dst0;
  const double D0antiDst0_BarrierR_BLHQN = (D0antiDst0_ON != 0) ? (D0antiDst0_BarrierR_BLHQ / _B1_R0_antiDst0) : 0.0;

  // Calculate mass-dependent width using the pole-normalized von Hippel-Quigg barrier ratio
  // BLHQN = B_1(q) / B_1(q_0), which equals 1 at q = q_0 so that Gamma(M_Dst0) = G_Dst0.
  const double Gamma_Dst0antiD0 = Gamma(G_Dst0,     m_D0pi0,     M_Dst0,     q_D0pi0,     _q0_Dst0,     Dst0antiD0_BarrierR_BLHQN, 1);
  const double Gamma_D0antiDst0 = (D0antiDst0_ON != 0) ? Gamma(G_antiDst0, m_pi0antiD0, M_antiDst0, q_pi0antiD0, _q0_antiDst0, D0antiDst0_BarrierR_BLHQN, 1) : 0.0;
  if (nEvt <= nPrintEvt) 
  {
	    std::cout << "Gamma_Dst0antiD0: " << Gamma_Dst0antiD0 << std::endl;
	    if (D0antiDst0_ON != 0) std::cout << "Gamma_D0antiDst0: " << Gamma_D0antiDst0 << std::endl;
  }
  
  // Calculate line shape
  const EvtComplex BW_Dst0antiD0_lineshape =                         1 / (_M2_Dst0     - s_D0pi0     - i_*M_Dst0    *Gamma_Dst0antiD0);
  const EvtComplex BW_D0antiDst0_lineshape = (D0antiDst0_ON != 0) ? (1 / (_M2_antiDst0 - s_pi0antiD0 - i_*M_antiDst0*Gamma_D0antiDst0)) : EvtComplex(0.0,0.0);
  if (nEvt <= nPrintEvt) 
  {
	    std::cout << "BW_Dst0antiD0_lineshape AMP at pole:" << 1 / ( - i_ * M_Dst0    * Gamma_Dst0antiD0 ) << std::endl;
	    if (D0antiDst0_ON != 0) std::cout << "BW_D0antiDst0_lineshape AMP at pole:" << 1 / ( - i_ * M_antiDst0* Gamma_D0antiDst0 ) << std::endl;
  }

  // 3 spin-1 polarization basis vectors of X (eps0, eps1, eps2) are passed in above

  // Calculate spin factors

  // \sum_{{s_z}_{\X}~{s_z}_{\Dstz}}\bra{(\Dz\pi^0)_{L = 1}}\mathcal{M}_{\Dstz}\ket{\Dstz}\bra{(\Dstz\Dzb)_{L = 0}}\mathcal{M}_{\X}\ket{\X} 

  const EvtVector4C L1_D0pi0     =                        L1(p4_D0pi0,     q4_D0pi0);
  const EvtVector4C L1_pi0antiD0 = (D0antiDst0_ON != 0) ? L1(p4_pi0antiD0, q4_pi0antiD0) : EvtVector4C();

  EvtComplex Spin_Xeps0_D0pi0_S(0.0,0.0),     Spin_Xeps1_D0pi0_S(0.0,0.0),     Spin_Xeps2_D0pi0_S(0.0,0.0);
  EvtComplex Spin_Xeps0_pi0antiD0_S(0.0,0.0), Spin_Xeps1_pi0antiD0_S(0.0,0.0), Spin_Xeps2_pi0antiD0_S(0.0,0.0);

  // eps(i) are the 3 different spin projections of the spin 1 X
  // note that S = X.cont(L) means S = X_ν L^ν
  if (_hasS)
  {
	  Spin_Xeps0_D0pi0_S     = eps0.cont(L1_D0pi0);
	  Spin_Xeps1_D0pi0_S     = eps1.cont(L1_D0pi0);
	  Spin_Xeps2_D0pi0_S     = eps2.cont(L1_D0pi0);    
    if (D0antiDst0_ON != 0)
    {
      Spin_Xeps0_pi0antiD0_S = eps0.cont(L1_pi0antiD0);
      Spin_Xeps1_pi0antiD0_S = eps1.cont(L1_pi0antiD0);
      Spin_Xeps2_pi0antiD0_S = eps2.cont(L1_pi0antiD0);
    }
  }
  
  // \sum_{{s_z}_{\X}~{s_z}_{\Dstz}}\bra{(\Dz\pi^0)_{L = 1}}\mathcal{M}_{\Dstz}\ket{\Dstz}\bra{(\Dstz\Dzb)_{L = 2}}\mathcal{M}_{\X}\ket{\X}

  // already have the L1, from above

  EvtComplex Spin_Xeps0_D0pi0_D(0.0,0.0), Spin_Xeps1_D0pi0_D(0.0,0.0), Spin_Xeps2_D0pi0_D(0.0,0.0);
  EvtComplex Spin_Xeps0_pi0antiD0_D(0.0,0.0), Spin_Xeps1_pi0antiD0_D(0.0,0.0), Spin_Xeps2_pi0antiD0_D(0.0,0.0);

  // eps(i) are the 3 different spin projections of the spin 1 X

  // note that L = P.cont2(q) means L^μ = P^μν q_ν
  // presume (check) that L = P.cont2(q) also means L_μ = P_μν q^ν

  if (_hasD)
  {
    const EvtTensor4C L2_Dst0antiD0 = L2(p4_X,q4_X_Dst0antiD0);
    const EvtVector4C L2L1_D0pi0    = L2_Dst0antiD0.cont2(L1_D0pi0);

    Spin_Xeps0_D0pi0_D = eps0.cont(L2L1_D0pi0);
    Spin_Xeps1_D0pi0_D = eps1.cont(L2L1_D0pi0);
    Spin_Xeps2_D0pi0_D = eps2.cont(L2L1_D0pi0);

    if (D0antiDst0_ON != 0)
    {
      const EvtTensor4C L2_D0antiDst0 = L2(p4_X,q4_X_D0antiDst0);
      const EvtVector4C L2L1_pi0antiD0 = L2_D0antiDst0.cont2(L1_pi0antiD0);

      Spin_Xeps0_pi0antiD0_D = eps0.cont(L2L1_pi0antiD0);
      Spin_Xeps1_pi0antiD0_D = eps1.cont(L2L1_pi0antiD0);
      Spin_Xeps2_pi0antiD0_D = eps2.cont(L2L1_pi0antiD0);
    }
  }

  // Construct total S-wave amplitudes for each basis vector
  // Use unnormalized von Hippel-Quigg (BLHQ) barrier factors (no q^L numerator, since L1/L2 already carry q^L)
  EvtComplex total_BW_Dst0antiD0_0_S(0.0,0.0), total_BW_Dst0antiD0_1_S(0.0,0.0), total_BW_Dst0antiD0_2_S(0.0,0.0);
  EvtComplex total_BW_D0antiDst0_0_S(0.0,0.0), total_BW_D0antiDst0_1_S(0.0,0.0), total_BW_D0antiDst0_2_S(0.0,0.0);
  if (_hasS)
  {
      const EvtComplex scale_Dst0_S = Dst0antiD0_BarrierX_S_BLHQ * Dst0antiD0_BarrierR_BLHQ * BW_Dst0antiD0_lineshape;
      total_BW_Dst0antiD0_0_S = Spin_Xeps0_D0pi0_S * scale_Dst0_S;
      total_BW_Dst0antiD0_1_S = Spin_Xeps1_D0pi0_S * scale_Dst0_S;
      total_BW_Dst0antiD0_2_S = Spin_Xeps2_D0pi0_S * scale_Dst0_S;

    if (D0antiDst0_ON != 0)
    {
      const EvtComplex scale_antiDst0_S = D0antiDst0_BarrierX_S_BLHQ * D0antiDst0_BarrierR_BLHQ * BW_D0antiDst0_lineshape;
      total_BW_D0antiDst0_0_S = Spin_Xeps0_pi0antiD0_S * scale_antiDst0_S;
      total_BW_D0antiDst0_1_S = Spin_Xeps1_pi0antiD0_S * scale_antiDst0_S;
      total_BW_D0antiDst0_2_S = Spin_Xeps2_pi0antiD0_S * scale_antiDst0_S;
    }
  }
  
  // Construct total D-wave amplitudes for each basis vector
  // Use unnormalized von Hippel-Quigg (BLHQ) barrier factors (no q^L numerator, since L1/L2 already carry q^L)
  EvtComplex total_BW_Dst0antiD0_0_D(0.0,0.0), total_BW_Dst0antiD0_1_D(0.0,0.0), total_BW_Dst0antiD0_2_D(0.0,0.0);
  EvtComplex total_BW_D0antiDst0_0_D(0.0,0.0), total_BW_D0antiDst0_1_D(0.0,0.0), total_BW_D0antiDst0_2_D(0.0,0.0);
  if (_hasD)
  {
      const EvtComplex scale_Dst0_D = Dst0antiD0_BarrierX_D_BLHQ * Dst0antiD0_BarrierR_BLHQ * BW_Dst0antiD0_lineshape;
      total_BW_Dst0antiD0_0_D = Spin_Xeps0_D0pi0_D * scale_Dst0_D;
      total_BW_Dst0antiD0_1_D = Spin_Xeps1_D0pi0_D * scale_Dst0_D;
      total_BW_Dst0antiD0_2_D = Spin_Xeps2_D0pi0_D * scale_Dst0_D;

    if (D0antiDst0_ON != 0)
    {
      const EvtComplex scale_antiDst0_D = D0antiDst0_BarrierX_D_BLHQ * D0antiDst0_BarrierR_BLHQ * BW_D0antiDst0_lineshape;
      total_BW_D0antiDst0_0_D = Spin_Xeps0_pi0antiD0_D * scale_antiDst0_D;
      total_BW_D0antiDst0_1_D = Spin_Xeps1_pi0antiD0_D * scale_antiDst0_D;
      total_BW_D0antiDst0_2_D = Spin_Xeps2_pi0antiD0_D * scale_antiDst0_D;
    }
  }
  
  // Sum S and D wave for each basis vector, in proportions provided by DECAY.DEC
  EvtComplex total_BW_Dst0antiD0_0 = as*total_BW_Dst0antiD0_0_S + ad*total_BW_Dst0antiD0_0_D;
  EvtComplex total_BW_Dst0antiD0_1 = as*total_BW_Dst0antiD0_1_S + ad*total_BW_Dst0antiD0_1_D;
  EvtComplex total_BW_Dst0antiD0_2 = as*total_BW_Dst0antiD0_2_S + ad*total_BW_Dst0antiD0_2_D;

  EvtComplex total_BW_D0antiDst0_0 = (D0antiDst0_ON != 0) ? (as*total_BW_D0antiDst0_0_S + ad*total_BW_D0antiDst0_0_D) : EvtComplex(0.0,0.0);
  EvtComplex total_BW_D0antiDst0_1 = (D0antiDst0_ON != 0) ? (as*total_BW_D0antiDst0_1_S + ad*total_BW_D0antiDst0_1_D) : EvtComplex(0.0,0.0);
  EvtComplex total_BW_D0antiDst0_2 = (D0antiDst0_ON != 0) ? (as*total_BW_D0antiDst0_2_S + ad*total_BW_D0antiDst0_2_D) : EvtComplex(0.0,0.0);

  // Normalize by 1/sqrt(2) when summing both intermediate D*0 anti-D0 and D0 anti-D*0 states
  const double res_norm = _res_norm;

  // Final < D0 pi0 anti-D0 | X > amplitude, D*D vs DD* relative phase is fixed to + by C conservation
  EvtComplex total_0 = (total_BW_Dst0antiD0_0 + D0antiDst0_ON * total_BW_D0antiDst0_0) * res_norm;
  EvtComplex total_1 = (total_BW_Dst0antiD0_1 + D0antiDst0_ON * total_BW_D0antiDst0_1) * res_norm;
  EvtComplex total_2 = (total_BW_Dst0antiD0_2 + D0antiDst0_ON * total_BW_D0antiDst0_2) * res_norm;
  
  //
  // _swap versions of the above (where relevant)
  
  EvtComplex total_0_swap(0.0,0.0);
  EvtComplex total_1_swap(0.0,0.0);
  EvtComplex total_2_swap(0.0,0.0);

  if (swap_ON != 0)
  {
	  // Updated 2026 December 7:
	  // Pure D0 <-> anti-D0 four-momentum swap in the X rest frame (no spatial 3-momentum
	  // negation), matching Eq. (2.16). Together with charge-conjugate q4_ differences,
	  // total_k_swap == +total_k, so for D0antiDst0_ON = 1 both swap_ON = 1 (full Eq. 2.16)
	  // and swap_ON = 0 (single amplitude) yield the exact same raw amplitude (A1 + A2)/sqrt(2)
	  // (after Finalize rescaling) and physical C = +1 distribution.
	  const EvtVector4R p4_D0_swap     = p4_antiD0;
	  const EvtVector4R p4_pi0_swap    = p4_pi0;
	  const EvtVector4R p4_antiD0_swap = p4_D0;
	  // Before 2026 December 7 this negated spatial 3-momenta (px, py, pz -> -px, -py, -pz),
	  // which previously canceled the minus sign from cyclic q4_pi0antiD0 (giving C = -1 for both swap_ON = 0 and 1):
	  // const EvtVector4R p4_D0_swap(antiD0->getP4().get(0),-antiD0->getP4().get(1),-antiD0->getP4().get(2),-antiD0->getP4().get(3));
	  // const EvtVector4R p4_pi0_swap(pi0->getP4().get(0),-pi0->getP4().get(1),-pi0->getP4().get(2),-pi0->getP4().get(3));
	  // const EvtVector4R p4_antiD0_swap(D0->getP4().get(0),-D0->getP4().get(1),-D0->getP4().get(2),-D0->getP4().get(3));
	  
	  const EvtVector4R p4_D0pi0_swap     = p4_D0_swap  + p4_pi0_swap;
	  const EvtVector4R p4_pi0antiD0_swap = (D0antiDst0_ON != 0) ? (p4_pi0_swap + p4_antiD0_swap) : EvtVector4R();
	
	  const EvtVector4R q4_D0pi0_swap     = p4_D0_swap  - p4_pi0_swap;
	  const EvtVector4R q4_pi0antiD0_swap = (D0antiDst0_ON != 0) ? (p4_antiD0_swap - p4_pi0_swap) : EvtVector4R();
	  // Before 2026 December 7 this was the old cyclic (unphysical C = -1 when summed with +): 
	  //                                    p4_pi0_swap - p4_antiD0_swap
	  
	  const double s_D0pi0_swap     = (p4_D0pi0_swap).mass2();
	  const double s_pi0antiD0_swap = (D0antiDst0_ON != 0) ? (p4_pi0antiD0_swap).mass2() : 0.0;

	  const double m_D0pi0_swap     = (s_D0pi0_swap > 0.0)     ? sqrt(s_D0pi0_swap)     : 0.0;
	  const double m_pi0antiD0_swap = (D0antiDst0_ON != 0 && s_pi0antiD0_swap > 0.0) ? sqrt(s_pi0antiD0_swap) : 0.0;
	
	  const EvtVector4R q4_X_Dst0antiD0_swap = _hasD ? (p4_D0pi0_swap - p4_antiD0_swap) : EvtVector4R();
	  const EvtVector4R q4_X_D0antiDst0_swap = (_hasD && D0antiDst0_ON != 0) ? (p4_pi0antiD0_swap - p4_D0_swap) : EvtVector4R();
	  // Before 2026 December 7, old version (no effect since L2 is quadratic in q4_X): p4_D0_swap - p4_pi0antiD0_swap
	
	  // L = 0 von Hippel-Quigg barrier factor B_0(q) = 1.0 identically
	  const double Dst0antiD0_BarrierX_S_BLHQ_swap = 1.0;
	  const double D0antiDst0_BarrierX_S_BLHQ_swap = 1.0;
	
	  // Unused new option
	  //  double Dst0antiD0_BarrierX_S_BLHQN_swap = BarrierHQ(0,r_X,Breakup(p4_X.mass(),m_D0pi0_swap,M_antiD0),Breakup(M_X,m_D0pi0_swap,M_antiD0));
	  //  double D0antiDst0_BarrierX_S_BLHQN_swap = BarrierHQ(0,r_X,Breakup(p4_X.mass(),M_D0,m_pi0antiD0_swap),Breakup(M_X,M_D0,m_pi0antiD0_swap));
	
	  double Dst0antiD0_BarrierX_D_BLHQ_swap = 0.0;
	  double D0antiDst0_BarrierX_D_BLHQ_swap = 0.0;
	  if (_hasD)
	  {
		Dst0antiD0_BarrierX_D_BLHQ_swap = BarrierHQ(2, r_X, Breakup(m_X, m_D0pi0_swap, M_antiD0));
		if (D0antiDst0_ON != 0)
		{
		  D0antiDst0_BarrierX_D_BLHQ_swap = BarrierHQ(2, r_X, Breakup(m_X, M_D0, m_pi0antiD0_swap));
		}
	  }

	  // Unused new option
	  //  double Dst0antiD0_BarrierX_D_BLHQN_swap = BarrierHQ(2,r_X,Breakup(p4_X.mass(),m_D0pi0_swap,M_antiD0),Breakup(M_X,m_D0pi0_swap,M_antiD0));
	  //  double D0antiDst0_BarrierX_D_BLHQN_swap = BarrierHQ(2,r_X,Breakup(p4_X.mass(),M_D0,m_pi0antiD0_swap),Breakup(M_X,M_D0,m_pi0antiD0_swap));
	
	  const double q_D0pi0_swap     = Breakup(m_D0pi0_swap, M_D0, M_pi0);
	  const double q_pi0antiD0_swap = (D0antiDst0_ON != 0) ? Breakup(m_pi0antiD0_swap, M_pi0, M_antiD0) : 0.0;

	  const double Dst0antiD0_BarrierR_BLHQ_swap = BarrierHQ(1, r_Dst, q_D0pi0_swap);
	  const double D0antiDst0_BarrierR_BLHQ_swap = (D0antiDst0_ON != 0) ? BarrierHQ(1, r_Dst, q_pi0antiD0_swap) : 0.0;
	
	  const double Dst0antiD0_BarrierR_BLHQN_swap = Dst0antiD0_BarrierR_BLHQ_swap / _B1_R0_Dst0;
	  const double D0antiDst0_BarrierR_BLHQN_swap = (D0antiDst0_ON != 0) ? (D0antiDst0_BarrierR_BLHQ_swap / _B1_R0_antiDst0) : 0.0;
	
	  const double Gamma_Dst0antiD0_swap = Gamma(G_Dst0,     m_D0pi0_swap,     M_Dst0,     q_D0pi0_swap,     _q0_Dst0,     Dst0antiD0_BarrierR_BLHQN_swap, 1);
	  const double Gamma_D0antiDst0_swap = (D0antiDst0_ON != 0) ? Gamma(G_antiDst0, m_pi0antiD0_swap, M_antiDst0, q_pi0antiD0_swap, _q0_antiDst0, D0antiDst0_BarrierR_BLHQN_swap, 1) : 0.0;
	  if (nEvt <= nPrintEvt) 
	  {
		std::cout << "Gamma_Dst0antiD0_swap: " << Gamma_Dst0antiD0_swap << std::endl;
		if (D0antiDst0_ON != 0) std::cout << "Gamma_D0antiDst0_swap: " << Gamma_D0antiDst0_swap << std::endl;
	  }
	
	  const EvtComplex BW_Dst0antiD0_lineshape_swap = 1 / (_M2_Dst0     - s_D0pi0_swap     - i_*M_Dst0    *Gamma_Dst0antiD0_swap);
	  const EvtComplex BW_D0antiDst0_lineshape_swap = (D0antiDst0_ON != 0) ? (1 / (_M2_antiDst0 - s_pi0antiD0_swap - i_*M_antiDst0*Gamma_D0antiDst0_swap)) : EvtComplex(0.0,0.0);
	  if (nEvt <= nPrintEvt) 
	  {
		std::cout << "BW_Dst0antiD0_lineshape_swap AMP at pole:"<< 1 / ( - i_ * M_Dst0    * Gamma_Dst0antiD0_swap ) << std::endl;
		if (D0antiDst0_ON != 0) std::cout << "BW_D0antiDst0_lineshape_swap AMP at pole:"<< 1 / ( - i_ * M_antiDst0* Gamma_D0antiDst0_swap ) << std::endl;
	  }
	  
	  const EvtVector4C L1_D0pi0_swap     = L1(p4_D0pi0_swap,    q4_D0pi0_swap);
	  const EvtVector4C L1_pi0antiD0_swap = (D0antiDst0_ON != 0) ? L1(p4_pi0antiD0_swap, q4_pi0antiD0_swap) : EvtVector4C();
	  
	  EvtComplex Spin_Xeps0_D0pi0_S_swap(0.0,0.0),     Spin_Xeps1_D0pi0_S_swap(0.0,0.0),     Spin_Xeps2_D0pi0_S_swap(0.0,0.0);
	  EvtComplex Spin_Xeps0_pi0antiD0_S_swap(0.0,0.0), Spin_Xeps1_pi0antiD0_S_swap(0.0,0.0), Spin_Xeps2_pi0antiD0_S_swap(0.0,0.0);
	  
	  // note that S = X.cont(L) means S = X_ν L^ν
	  if (_hasS)
	  {
		Spin_Xeps0_D0pi0_S_swap     = eps0.cont(L1_D0pi0_swap);
		Spin_Xeps1_D0pi0_S_swap     = eps1.cont(L1_D0pi0_swap);
		Spin_Xeps2_D0pi0_S_swap     = eps2.cont(L1_D0pi0_swap);
	
		if (D0antiDst0_ON != 0)
		{
		  Spin_Xeps0_pi0antiD0_S_swap = eps0.cont(L1_pi0antiD0_swap);
		  Spin_Xeps1_pi0antiD0_S_swap = eps1.cont(L1_pi0antiD0_swap);
		  Spin_Xeps2_pi0antiD0_S_swap = eps2.cont(L1_pi0antiD0_swap);
		}
	  }
	
	  EvtComplex Spin_Xeps0_D0pi0_D_swap(0.0,0.0), Spin_Xeps1_D0pi0_D_swap(0.0,0.0), Spin_Xeps2_D0pi0_D_swap(0.0,0.0);
	  EvtComplex Spin_Xeps0_pi0antiD0_D_swap(0.0,0.0), Spin_Xeps1_pi0antiD0_D_swap(0.0,0.0), Spin_Xeps2_pi0antiD0_D_swap(0.0,0.0);
	
	  if (_hasD)
	  {
		const EvtTensor4C L2_Dst0antiD0_swap = L2(p4_X,q4_X_Dst0antiD0_swap);
		const EvtVector4C L2L1_D0pi0_swap    = L2_Dst0antiD0_swap.cont2(L1_D0pi0_swap);

		Spin_Xeps0_D0pi0_D_swap = eps0.cont(L2L1_D0pi0_swap);
		Spin_Xeps1_D0pi0_D_swap = eps1.cont(L2L1_D0pi0_swap);
		Spin_Xeps2_D0pi0_D_swap = eps2.cont(L2L1_D0pi0_swap);
	
		if (D0antiDst0_ON != 0)
		{
		  const EvtTensor4C L2_D0antiDst0_swap = L2(p4_X,q4_X_D0antiDst0_swap);
		  const EvtVector4C L2L1_pi0antiD0_swap = L2_D0antiDst0_swap.cont2(L1_pi0antiD0_swap);

		  Spin_Xeps0_pi0antiD0_D_swap = eps0.cont(L2L1_pi0antiD0_swap);
		  Spin_Xeps1_pi0antiD0_D_swap = eps1.cont(L2L1_pi0antiD0_swap);
		  Spin_Xeps2_pi0antiD0_D_swap = eps2.cont(L2L1_pi0antiD0_swap);
		}
	  }
	
	  EvtComplex total_BW_Dst0antiD0_0_S_swap(0.0,0.0), total_BW_Dst0antiD0_1_S_swap(0.0,0.0), total_BW_Dst0antiD0_2_S_swap(0.0,0.0);
	  EvtComplex total_BW_D0antiDst0_0_S_swap(0.0,0.0), total_BW_D0antiDst0_1_S_swap(0.0,0.0), total_BW_D0antiDst0_2_S_swap(0.0,0.0);
	  if (_hasS)
	  {
		const EvtComplex scale_Dst0_S_swap = Dst0antiD0_BarrierX_S_BLHQ_swap * Dst0antiD0_BarrierR_BLHQ_swap * BW_Dst0antiD0_lineshape_swap;
		total_BW_Dst0antiD0_0_S_swap = Spin_Xeps0_D0pi0_S_swap * scale_Dst0_S_swap;
		total_BW_Dst0antiD0_1_S_swap = Spin_Xeps1_D0pi0_S_swap * scale_Dst0_S_swap;
		total_BW_Dst0antiD0_2_S_swap = Spin_Xeps2_D0pi0_S_swap * scale_Dst0_S_swap;
	
		if (D0antiDst0_ON != 0)
		{
		  const EvtComplex scale_antiDst0_S_swap = D0antiDst0_BarrierX_S_BLHQ_swap * D0antiDst0_BarrierR_BLHQ_swap * BW_D0antiDst0_lineshape_swap;
		  total_BW_D0antiDst0_0_S_swap = Spin_Xeps0_pi0antiD0_S_swap * scale_antiDst0_S_swap;
		  total_BW_D0antiDst0_1_S_swap = Spin_Xeps1_pi0antiD0_S_swap * scale_antiDst0_S_swap;
		  total_BW_D0antiDst0_2_S_swap = Spin_Xeps2_pi0antiD0_S_swap * scale_antiDst0_S_swap;
		}
	  }
	
	  EvtComplex total_BW_Dst0antiD0_0_D_swap(0.0,0.0), total_BW_Dst0antiD0_1_D_swap(0.0,0.0), total_BW_Dst0antiD0_2_D_swap(0.0,0.0);
	  EvtComplex total_BW_D0antiDst0_0_D_swap(0.0,0.0), total_BW_D0antiDst0_1_D_swap(0.0,0.0), total_BW_D0antiDst0_2_D_swap(0.0,0.0);
	  if (_hasD)
	  {
		const EvtComplex scale_Dst0_D_swap = Dst0antiD0_BarrierX_D_BLHQ_swap * Dst0antiD0_BarrierR_BLHQ_swap * BW_Dst0antiD0_lineshape_swap;
		total_BW_Dst0antiD0_0_D_swap = Spin_Xeps0_D0pi0_D_swap * scale_Dst0_D_swap;
		total_BW_Dst0antiD0_1_D_swap = Spin_Xeps1_D0pi0_D_swap * scale_Dst0_D_swap;
		total_BW_Dst0antiD0_2_D_swap = Spin_Xeps2_D0pi0_D_swap * scale_Dst0_D_swap;
	
		if (D0antiDst0_ON != 0)
		{
		  const EvtComplex scale_antiDst0_D_swap = D0antiDst0_BarrierX_D_BLHQ_swap * D0antiDst0_BarrierR_BLHQ_swap * BW_D0antiDst0_lineshape_swap;
		  total_BW_D0antiDst0_0_D_swap = Spin_Xeps0_pi0antiD0_D_swap * scale_antiDst0_D_swap;
		  total_BW_D0antiDst0_1_D_swap = Spin_Xeps1_pi0antiD0_D_swap * scale_antiDst0_D_swap;
		  total_BW_D0antiDst0_2_D_swap = Spin_Xeps2_pi0antiD0_D_swap * scale_antiDst0_D_swap;
		}
	  }
	
	  EvtComplex total_BW_Dst0antiD0_0_swap = as*total_BW_Dst0antiD0_0_S_swap + ad*total_BW_Dst0antiD0_0_D_swap;
	  EvtComplex total_BW_Dst0antiD0_1_swap = as*total_BW_Dst0antiD0_1_S_swap + ad*total_BW_Dst0antiD0_1_D_swap;
	  EvtComplex total_BW_Dst0antiD0_2_swap = as*total_BW_Dst0antiD0_2_S_swap + ad*total_BW_Dst0antiD0_2_D_swap;
	
	  EvtComplex total_BW_D0antiDst0_0_swap = (D0antiDst0_ON != 0) ? (as*total_BW_D0antiDst0_0_S_swap + ad*total_BW_D0antiDst0_0_D_swap) : EvtComplex(0.0,0.0);
	  EvtComplex total_BW_D0antiDst0_1_swap = (D0antiDst0_ON != 0) ? (as*total_BW_D0antiDst0_1_S_swap + ad*total_BW_D0antiDst0_1_D_swap) : EvtComplex(0.0,0.0);
	  EvtComplex total_BW_D0antiDst0_2_swap = (D0antiDst0_ON != 0) ? (as*total_BW_D0antiDst0_2_S_swap + ad*total_BW_D0antiDst0_2_D_swap) : EvtComplex(0.0,0.0);

	  total_0_swap = (total_BW_Dst0antiD0_0_swap + D0antiDst0_ON * total_BW_D0antiDst0_0_swap) * res_norm;
	  total_1_swap = (total_BW_Dst0antiD0_1_swap + D0antiDst0_ON * total_BW_D0antiDst0_1_swap) * res_norm;
	  total_2_swap = (total_BW_Dst0antiD0_2_swap + D0antiDst0_ON * total_BW_D0antiDst0_2_swap) * res_norm;
  }
  
  // Finalize

  if (nEvt <= nPrintEvt) std::cout <<  "total_0" << total_0 << std::endl ;
  if (nEvt <= nPrintEvt) std::cout <<  "total_1" << total_1 << std::endl ;
  if (nEvt <= nPrintEvt) std::cout <<  "total_2" << total_2 << std::endl ;

  if (nEvt <= nPrintEvt) std::cout <<  "total_0_swap" << swap_ON * total_0_swap << std::endl ;
  if (nEvt <= nPrintEvt) std::cout <<  "total_1_swap" << swap_ON * total_1_swap << std::endl ;
  if (nEvt <= nPrintEvt) std::cout <<  "total_2_swap" << swap_ON * total_2_swap << std::endl ;

  // Normalize by 1/sqrt(2) only when explicitly summing the swapped final state
  const double swap_norm = _swap_norm;

  amp_0 = (total_0 + swap_ON * total_0_swap) * swap_norm;
  amp_1 = (total_1 + swap_ON * total_1_swap) * swap_norm;
  amp_2 = (total_2 + swap_ON * total_2_swap) * swap_norm;

  // When both D0antiDst0_ON = 1 and swap_ON = 1, total_k is already C = +1 symmetric
  // (total_k_swap == total_k), so summing both superpositions introduces an extra sqrt(2)
  // factor (A1 + A2 vs. (A1 + A2)/sqrt(2)). Rescale by 1/sqrt(2) so swap_ON = 0 and
  // swap_ON = 1 pass the exact same raw amplitude (A1 + A2)/sqrt(2) to vertex() and
  // share a single initProbMax() scale.
  if (D0antiDst0_ON != 0 && swap_ON != 0)
  {
    const double double_sym_norm = _double_sym_norm;
    amp_0 *= double_sym_norm;
    amp_1 *= double_sym_norm;
    amp_2 *= double_sym_norm;
  }

  if (suppressPrint) nEvt = saved_nEvt;
}

double EvtXtoD0D0Bpi0::Breakup( const double& m12, const double& m1, const double& m2 )
{
    double p_p = 0.0;
    if ((m1 + m2) >= m12) {
        std::cout << "Breakup m1 + m2 >= m12. As failsafe, we set the breakup momentum to zero.\n";
    } else {
        p_p = sqrt( ( m12*m12 - (m1+m2)*(m1+m2) ) * ( m12*m12 - (m1-m2)*(m1-m2) ) / (4*m12*m12) );
    }
    if (nEvt <= nPrintEvt) std::cout << "EvtXtoD0D0Bpi0::Breakup called with result: M12 " << m12 << " M1 " << m1 << "  M2 " << m2 << "  Breakup " << p_p << std::endl;
    return p_p;
}

double EvtXtoD0D0Bpi0::Gamma(const double& GammaR, const double& mab , const double& mr, const double& p_mab, const double& p_mr, const double& BWbf, const double& J)
{
    const double q_ratio = p_mab / p_mr;
    const double q_factor = (J == 1.0) ? (q_ratio * q_ratio * q_ratio) : pow( q_ratio, (2*J)+1 );
    double Gamma = GammaR * (mr / mab) * q_factor * (BWbf * BWbf);
    if (nEvt <= nPrintEvt) std::cout << "EvtXtoD0D0Bpi0::Gamma called with result: " << Gamma << std::endl;
    return Gamma;
}

// Normalized to z = (r*q_0)^2 = 1, where q_0 = q(m_ab = m_r)
double EvtXtoD0D0Bpi0::Barrier( const int Spin, const double& d , const double& q_ab, const double& q_r)
{
	const double z = d*d*q_ab*q_ab;
	const double z0 = d*d*q_r*q_r;
	double F;
	if      (Spin == 2) F = sqrt((((z0-3.0)*(z0-3.0))+(9.0*z0))/(((z-3.0)*(z-3.0))+(9.0*z)));
	else if (Spin == 1) F = sqrt((1.0+z0)/(1.0+z));
	else if (Spin == 0) F = 1.0;
	else{
	    std::cout << "ERROR: Spin > 2" << std::endl;
	    exit(1);
	}
	if (nEvt <= nPrintEvt) std::cout << "EvtXtoD0D0Bpi0::Barrier (Normalized to z = (r*q_0)^2 = 1, where q_0 = q(m_ab = m_r)) called with result: " << F << std::endl;
    return F;
}

// Normalized to z = (r*q)^2 = 1
double EvtXtoD0D0Bpi0::Barrier( const int Spin, const double& d , const double& q_ab)
{
	const double z = d*d*q_ab*q_ab;
	double F;
	if      (Spin == 2) F = sqrt((13.0*z*z)/(((z-3.0)*(z-3.0))+(9.0*z)));
	else if (Spin == 1) F = sqrt((2.0*z)/(1.0+z));
	else if (Spin == 0) F = 1.0;
	else{
	    std::cout << "ERROR: Spin > 2" << std::endl;
	    exit(1);
	}
	if (nEvt <= nPrintEvt) std::cout << "EvtXtoD0D0Bpi0::Barrier (Normalized to z = (r*q)^2 = 1)) called with result: " << F << std::endl;
    return F;
}

// Derived by Hippel and Quigg, Phys. Rev. D 5 (1972) 624.
// Used e.g. in JHEP 05 (2017) 143
double EvtXtoD0D0Bpi0::BarrierHQ( const int Spin, const double& d , const double& q_ab)
{
	const double z = d*d*q_ab*q_ab; // z = (r*|q|)^2
	double F;
	if      (Spin == 2) F = sqrt( 1.0 / (9.0 + 3.0*z + z*z) );
	else if (Spin == 1) F = sqrt( 1.0 / (1.0 + z) );
	else if (Spin == 0) F = 1.0;
	else{
	    std::cout << "ERROR: Spin > 2" << std::endl;
	    exit(1);
	}
	if (nEvt <= nPrintEvt) std::cout << "EvtXtoD0D0Bpi0::Barrier (Hipple and Quigg) called with result: " << F << std::endl;
    return F;
}

// Previous function, but now divided by the previous function evaluated at q_0
double EvtXtoD0D0Bpi0::BarrierHQ( const int Spin, const double& d , const double& q_ab, const double& q_r)
{
	const double z = d*d*q_ab*q_ab; // z = (r*|q|)^2
	const double z0 = d*d*q_r*q_r; // z0 = (r*|q0|)^2
	double F;
	if      (Spin == 2) F = sqrt( 1.0 / (9.0 + 3.0*z + z*z) ) / sqrt( 1.0 / (9.0 + 3.0*z0 + z0*z0) );
	else if (Spin == 1) F = sqrt( 1.0 / (1.0 + z) ) / sqrt( 1.0 / (1.0 + z0) ) ;
	else if (Spin == 0) F = 1.0;
	else{
	    std::cout << "ERROR: Spin > 2" << std::endl;
	    exit(1);
	}
	if (nEvt <= nPrintEvt) std::cout << "EvtXtoD0D0Bpi0::Barrier (Hipple and Quigg at q, divided by Hipple and Quigg at q_0) called with result: " << F << std::endl;
    return F;
}

EvtTensor4C EvtXtoD0D0Bpi0::P1(const EvtVector4R& p4)
{
    EvtTensor4C g_uv,P1_uv;  // remember, the tensor g_μν = the tensor g^μν, and here P1_uv = P1^μν

    // The metric tensor g^μν
    g_uv.setdiag(1.0,-1.0,-1.0,-1.0); 

    EvtVector4R p_u = p4; // just so I can keep track, this is p^μ
    EvtVector4R p_v = p4; // just so I can keep track, this is p^ν
    double M2 = p4.mass2(); // this is M^2

    // note that T=directProd(k,p) has components T^μν = k^μ p^ν
    P1_uv =    (
                    EvtGenFunctions::directProd(p_u,p_v) * (1 / M2)
               +
                    ( -1 ) * g_uv
               );

    return P1_uv;
}


EvtVector4C EvtXtoD0D0Bpi0::L1(const EvtVector4R& p4, const EvtVector4R& q4)
{
    EvtTensor4C P1_uv; // P1_uv = P1^μν
    EvtVector4C L1_u; // L1_u = L1^μ

    // note that L = P.cont2(q) means L^μ = P^μν q_ν
    EvtVector4R q4_v = q4; // just so I can keep track
    P1_uv = P1(p4);
    L1_u  = (-1) * P1_uv.cont2(q4_v); 

    return L1_u;
}

EvtTensor4C EvtXtoD0D0Bpi0::L2(const EvtVector4R& p4, const EvtVector4R& q4)
{
    EvtTensor4C L2_ab;

    // Let's see if we can construct the L2(X) tensor
    // Use zero-copy const& aliases so index tracking stays clear without recomputing P1(p4)/L1(p4,q4)
    const EvtTensor4C P1_ab = P1(p4); // just so I can keep track
    const EvtTensor4C& P1_uv = P1_ab; // just so I can keep track
    const EvtVector4C L1_a = (-1.0) * P1_ab.cont2(q4); // just so I can keep track
    const EvtVector4C& L1_b = L1_a; // just so I can keep track
    const EvtVector4R& q4_u = q4; // just so I can keep track
    const EvtVector4R& q4_v = q4; // just so I can keep track

    // note that T=directProd(k,p) has components T^μν = k^μ p^ν
    // presume (check) that T_μν = k_μ p_ν = T^μν = k^μ p^ν
    // note that L = P.cont2(q) means L^μ = P^μν q_ν
    // presume (check) that L = P.cont2(q) also means L_μ = P_μν q^ν
    L2_ab = EvtGenFunctions::directProd(L1_a,L1_b) - (1.0/3.0) * P1_ab * cont(P1_uv,EvtGenFunctions::directProd(q4_u,q4_v));

    return L2_ab;
}

void EvtXtoD0D0Bpi0::dalitzPlotLimits( double s12, double M, double m1, double m2, double m3, double& s23_min_out, double& s23_max_out ) const
{
    if (s12 <= 0.0)
    {
        s23_min_out = 0.0;
        s23_max_out = 0.0;
        return;
    }
    const double inv_2sqrt_s12 = 1.0 / (2.0 * sqrt(s12));
    const double E2star = (s12 - m1*m1 + m2*m2) * inv_2sqrt_s12;
    const double E3star = (M*M - s12 - m3*m3) * inv_2sqrt_s12;
    const double p2star = sqrt(std::max(0.0, E2star*E2star - m2*m2));
    const double p3star = sqrt(std::max(0.0, E3star*E3star - m3*m3));
    const double sumE   = E2star + E3star;
    const double p_sum  = p2star + p3star;
    const double p_diff = p2star - p3star;
    s23_min_out = sumE*sumE - p_sum*p_sum;
    s23_max_out = sumE*sumE - p_diff*p_diff;
}

double EvtXtoD0D0Bpi0::computeBWRatioMax( double M_X, double m1, double m2, double m3 )
{
    const unsigned long int saved_nEvt = nEvt;
    nEvt = nPrintEvt + 1;

    const double mag_as = abs(_as);
    const double mag_ad = abs(_ad);
    const double M_Dst0 = _M_Dst0;
    const double G_Dst0 = _G_Dst0;
    const double g1     = M_Dst0 * G_Dst0;
    const double p_flat = _hasS ? _bw_p_flat_S : _bw_p_flat_D;
    const double p1     = (D0antiDst0_ON != 0) ? 0.5 * (1.0 - p_flat) : (1.0 - p_flat);
    const double pf1    = (D0antiDst0_ON != 0) ? 0.5 * p_flat         : p_flat;

    const double m12_min       = m1 + m2;
    const double m12_max       = M_X - m3;
    const double s12_min       = m12_min * m12_min;
    const double s12_max       = m12_max * m12_max;
    const double span12_global = s12_max - s12_min;
    const double q0_R          = (M_Dst0 > m12_min) ? Breakup(M_Dst0, m1, m2) : 0.0;

    if (m12_max <= m12_min || span12_global <= 0.0 || q0_R <= 0.0 || G_Dst0 <= 0.0 || (p1 + pf1) <= 0.0)
    {
        nEvt = saved_nEvt;
        return 1.0;
    }

    const double dth1  = atan((s12_max - _M2_Dst0) / g1) - atan((s12_min - _M2_Dst0) / g1);
    const double B1_R0 = BarrierHQ(1, r_Dst, q0_R);
    if (dth1 <= 0.0 || B1_R0 <= 0.0)
    {
        nEvt = saved_nEvt;
        return 1.0;
    }

    auto evalRatio1 = [&](double m12) -> double {
        if (m12 <= m12_min || m12 >= m12_max) return 0.0;

        const double q_R = Breakup(m12, m1, m2);
        const double q_X = Breakup(M_X, m12, m3);

        const double E12     = (M_X * M_X + m12 * m12 - m3 * m3) / (2.0 * M_X);
        const double gamma12 = E12 / m12;

        const double B0_X  = BarrierHQ(0, r_X, q_X);
        const double B2_X  = BarrierHQ(2, r_X, q_X);
        const double B1_R  = BarrierHQ(1, r_Dst, q_R);
        const double B1_RN = B1_R / B1_R0;

        const double Gamma_m = Gamma(G_Dst0, m12, M_Dst0, q_R, q0_R, B1_RN, 1);
        const double dm2     = M_Dst0 * M_Dst0 - m12 * m12;
        const double mG      = M_Dst0 * Gamma_m;
        const double denom2  = dm2 * dm2 + mG * mG;
        if (denom2 <= 0.0) return 0.0;

        const double wave_bound = mag_as * B0_X + (8.0 / 3.0) * mag_ad * q_X * q_X * B2_X;
        const double a1         = wave_bound * (2.0 * gamma12 * q_R) * B1_R / sqrt(denom2);

        const double s12 = m12 * m12;
        double s23_lo = 0.0, s23_hi = 0.0;
        dalitzPlotLimits(s12, M_X, m1, m2, m3, s23_lo, s23_hi);
        const double span23 = std::max(0.0, s23_hi - s23_lo);
        if (span23 <= 0.0) return 0.0;

        const double w_branch1 = p1 / ((dm2 * dm2 + g1 * g1) * span23)
                               + pf1 * (dth1 / g1) / (span12_global * span23);
        return (w_branch1 > 0.0) ? ((a1 * a1) / w_branch1) : 0.0;
    };

    double ratio_max = 0.0;
    const int nFull = 100;
    const double eps = 1.0e-9 * (m12_max - m12_min);
    for (int i = 0; i <= nFull; ++i)
    {
        const double m12 = (m12_min + eps) + (m12_max - m12_min - 2.0 * eps) * (double(i) / nFull);
        ratio_max = std::max(ratio_max, evalRatio1(m12));
    }
    for (int k = -40; k <= 40; ++k)
    {
        const double m12 = M_Dst0 + 0.25 * G_Dst0 * k;
        ratio_max = std::max(ratio_max, evalRatio1(m12));
    }

    // General guard if the swapped D*0 / anti-D*0 masses or widths differ
    if (D0antiDst0_ON != 0 && (m1 != m3 || _M_Dst0 != _M_antiDst0 || _G_Dst0 != _G_antiDst0))
    {
        const double M_antiDst0 = _M_antiDst0;
        const double G_antiDst0 = _G_antiDst0;
        const double g2 = M_antiDst0 * G_antiDst0;
        const double m23_min = m2 + m3;
        const double m23_max = M_X - m1;
        const double s23_min = m23_min * m23_min;
        const double s23_max = m23_max * m23_max;
        const double span23_global = s23_max - s23_min;
        const double dth2 = atan((s23_max - _M2_antiDst0) / g2) - atan((s23_min - _M2_antiDst0) / g2);
        const double q0_2 = (M_antiDst0 > m23_min) ? Breakup(M_antiDst0, m2, m3) : 0.0;
        const double B1_R0_2 = (q0_2 > 0.0) ? BarrierHQ(1, r_Dst, q0_2) : 0.0;

        if (m23_max > m23_min && span23_global > 0.0 && q0_2 > 0.0 && B1_R0_2 > 0.0 && G_antiDst0 > 0.0 && dth2 > 0.0)
        {
            auto evalRatio2 = [&](double m23) -> double {
                if (m23 <= m23_min || m23 >= m23_max) return 0.0;

                const double q_R = Breakup(m23, m2, m3);
                const double q_X = Breakup(M_X, m1, m23);

                const double E23     = (M_X * M_X + m23 * m23 - m1 * m1) / (2.0 * M_X);
                const double gamma23 = E23 / m23;

                const double B0_X  = BarrierHQ(0, r_X, q_X);
                const double B2_X  = BarrierHQ(2, r_X, q_X);
                const double B1_R  = BarrierHQ(1, r_Dst, q_R);
                const double B1_RN = B1_R / B1_R0_2;

                const double Gamma_m = Gamma(G_antiDst0, m23, M_antiDst0, q_R, q0_2, B1_RN, 1);
                const double dm2     = M_antiDst0 * M_antiDst0 - m23 * m23;
                const double mG      = M_antiDst0 * Gamma_m;
                const double denom2  = dm2 * dm2 + mG * mG;
                if (denom2 <= 0.0) return 0.0;

                const double wave_bound = mag_as * B0_X + (8.0 / 3.0) * mag_ad * q_X * q_X * B2_X;
                const double a2         = wave_bound * (2.0 * gamma23 * q_R) * B1_R / sqrt(denom2);

                const double s23 = m23 * m23;
                double s12_lo = 0.0, s12_hi = 0.0;
                dalitzPlotLimits(s23, M_X, m3, m2, m1, s12_lo, s12_hi);
                const double span12 = std::max(0.0, s12_hi - s12_lo);
                if (span12 <= 0.0) return 0.0;

                const double w_branch2 = p1 * (dth1 * g2 / (dth2 * g1)) / ((dm2 * dm2 + g2 * g2) * span12)
                                       + pf1 * (dth1 / g1) / (span23_global * span12);
                return (w_branch2 > 0.0) ? ((a2 * a2) / w_branch2) : 0.0;
            };

            const double eps2 = 1.0e-9 * (m23_max - m23_min);
            for (int i = 0; i <= nFull; ++i)
            {
                const double m23 = (m23_min + eps2) + (m23_max - m23_min - 2.0 * eps2) * (double(i) / nFull);
                ratio_max = std::max(ratio_max, evalRatio2(m23));
            }
            for (int k = -40; k <= 40; ++k)
            {
                const double m23 = M_antiDst0 + 0.25 * G_antiDst0 * k;
                ratio_max = std::max(ratio_max, evalRatio2(m23));
            }
        }
    }

    nEvt = saved_nEvt;
    return (ratio_max > 0.0) ? ratio_max : 1.0;
}

void EvtXtoD0D0Bpi0::initializeBWPhaseSpace( EvtParticle *X )
{
    const unsigned int numdaughter = getNDaug();
    EvtId *daughters = getDaugs();

    // Ensure daughters exist and have valid masses (without running flat 3-body kinematics)
    bool resetDaughters = (X->getNDaug() == 0);
    if (numdaughter != X->getNDaug() && X->getNDaug() > 0) resetDaughters = true;
    if (numdaughter == X->getNDaug())
    {
    	for (unsigned int i = 0; i < numdaughter; ++i)
    	{
    		if (X->getDaug(i)->getId() != daughters[i] || X->getDaug(i)->mass() <= 0.0) // just keep in mind it would reset every trial if the model were ever adapted for a massless daughter like a photon
    		{
    			resetDaughters = true;
    			break;
    		}
    	}
    }
    if (resetDaughters)
    {
        if (X->getNDaug() > 0) X->deleteDaughters(true);
        X->makeDaughters(numdaughter, daughters);
        if (!X->generateMassTree())
        {
            X->initializePhaseSpace(numdaughter, daughters);
            setWeight(1.0);
            return;
        }
    }

    const double M  = X->mass();
    const double m1 = X->getDaug(0)->mass(); // D0
    const double m2 = X->getDaug(1)->mass(); // pi0
    const double m3 = X->getDaug(2)->mass(); // anti-D0

    if (M <= m1 + m2 + m3 || _G_Dst0 <= 0.0 || (D0antiDst0_ON != 0 && _G_antiDst0 <= 0.0))
    {
        X->initializePhaseSpace(numdaughter, daughters);
        setWeight(1.0);
        return;
    }

    const double s12_min       = (m1 + m2) * (m1 + m2);
    const double s12_max       = (M - m3)  * (M - m3);
    const double span12_global = s12_max - s12_min;
    const double s23_abs_min   = (m2 + m3) * (m2 + m3);
    const double s23_abs_max   = (M - m1)  * (M - m1);
    const double span23_global = s23_abs_max - s23_abs_min;

    const double s0_1    = _M2_Dst0;
    const double g1      = _M_Dst0 * _G_Dst0;
    const double th1_min = atan((s12_min - s0_1) / g1);
    const double th1_max = atan((s12_max - s0_1) / g1);
    const double dth1    = th1_max - th1_min;

    if (span12_global <= 0.0 || dth1 <= 0.0 || (D0antiDst0_ON != 0 && span23_global <= 0.0))
    {
        X->initializePhaseSpace(numdaughter, daughters);
        setWeight(1.0);
        return;
    }

    double s0_2 = 0.0, g2 = 1.0, th2_min = 0.0, dth2 = 1.0;
    if (D0antiDst0_ON != 0)
    {
        s0_2                 = _M2_antiDst0;
        g2                   = _M_antiDst0 * _G_antiDst0;
        th2_min              = atan((s23_abs_min - s0_2) / g2);
        const double th2_max = atan((s23_abs_max - s0_2) / g2);
        dth2                 = th2_max - th2_min;
        if (dth2 <= 0.0)
        {
            X->initializePhaseSpace(numdaughter, daughters);
            setWeight(1.0);
            return;
        }
    }

    const double p_flat = _hasS ? _bw_p_flat_S : _bw_p_flat_D;
    const double p1     = (D0antiDst0_ON != 0) ? 0.5 * (1.0 - p_flat) : (1.0 - p_flat);
    const double p2     = (D0antiDst0_ON != 0) ? 0.5 * (1.0 - p_flat) : 0.0;
    const double pf1    = (D0antiDst0_ON != 0) ? 0.5 * p_flat         : p_flat;
    const double pf2    = (D0antiDst0_ON != 0) ? 0.5 * p_flat         : 0.0;

    double s12 = 0.0, s23 = 0.0, w = 0.0;
    bool sampled = false;

    for (int attempt = 0; attempt < 1000; ++attempt)
    {
        const double u_ch = EvtRandom::Flat();
        if (u_ch < p1)
        {
            s12 = s0_1 + g1 * tan(th1_min + EvtRandom::Flat() * dth1);
            if (s12 <= s12_min || s12 >= s12_max) continue;
            double lo = 0.0, hi = 0.0;
            dalitzPlotLimits(s12, M, m1, m2, m3, lo, hi);
            if (hi <= lo) continue;
            s23 = lo + EvtRandom::Flat() * (hi - lo);
        }
        else if (u_ch < p1 + p2)
        {
            s23 = s0_2 + g2 * tan(th2_min + EvtRandom::Flat() * dth2);
            if (s23 <= s23_abs_min || s23 >= s23_abs_max) continue;
            double lo = 0.0, hi = 0.0;
            dalitzPlotLimits(s23, M, m3, m2, m1, lo, hi);
            if (hi <= lo) continue;
            s12 = lo + EvtRandom::Flat() * (hi - lo);
        }
        else if (D0antiDst0_ON == 0 || u_ch < p1 + p2 + pf1)
        {
        	s12 = s12_min + EvtRandom::Flat() * span12_global;
        	double lo = 0.0, hi = 0.0;
        	dalitzPlotLimits(s12, M, m1, m2, m3, lo, hi);
        	if (hi <= lo) continue;
        	s23 = lo + EvtRandom::Flat() * (hi - lo);
        }
        else
        {
            s23 = s23_abs_min + EvtRandom::Flat() * span23_global;
            double lo = 0.0, hi = 0.0;
            dalitzPlotLimits(s23, M, m3, m2, m1, lo, hi);
            if (hi <= lo) continue;
            s12 = lo + EvtRandom::Flat() * (hi - lo);
        }

        double s23_lo = 0.0, s23_hi = 0.0;
        dalitzPlotLimits(s12, M, m1, m2, m3, s23_lo, s23_hi);
        const double span23 = s23_hi - s23_lo;
        if (s23 <= s23_lo || s23 >= s23_hi || span23 <= 0.0) continue;

        double span12 = 1.0;
        if (D0antiDst0_ON != 0)
        {
            double s12_lo = 0.0, s12_hi = 0.0;
            dalitzPlotLimits(s23, M, m3, m2, m1, s12_lo, s12_hi);
            span12 = s12_hi - s12_lo;
            if (s12 <= s12_lo || s12 >= s12_hi || span12 <= 0.0) continue;
        }

        // Proposal density on flat (s12, s23) Dalitz space, rescaled by the M-only factor (dth1 / g1):
        //   w(s12, s23 | M) = (dth1 / g1) * g_norm(s12, s23 | M) = (w1 + w31) + (w2 + w32).
        // For a given parent mass M (held fixed across the accept/reject trials in EvtDecayAmp::makeDecay),
        // any pure M-dependent prefactor cancels identically out of p(s12, s23, Omega | M), while this
        // rescaling cancels the narrow BW denominator uniformly across the full M_X lineshape.
        const double d1  = s12 - s0_1;
        const double w1  = p1  / ((d1 * d1 + g1 * g1) * span23);
        const double w31 = pf1 * (dth1 / g1) / (span12_global * span23);
        double w2 = 0.0, w32 = 0.0;
        if (D0antiDst0_ON != 0)
        {
            const double d2 = s23 - s0_2;
            w2  = p2  * (dth1 * g2 / (dth2 * g1)) / ((d2 * d2 + g2 * g2) * span12);
            w32 = pf2 * (dth1 / g1) / (span23_global * span12);
        }
        w = (w1 + w31) + (w2 + w32);
        if (w > 0.0)
        {
            sampled = true;
            break;
        }
    }

    if (!sampled)
    {
        X->initializePhaseSpace(numdaughter, daughters);
        setWeight(1.0);
        return;
    }

    // Reconstruct 3-body 4-momenta (D0, pi0, anti-D0) in the X rest frame
    const double E3     = (M*M + m3*m3 - s12) / (2.0 * M);
    const double p3_mag = sqrt(std::max(0.0, E3*E3 - m3*m3));

    const double E1     = (M*M + m1*m1 - s23) / (2.0 * M);
    const double p1_mag = sqrt(std::max(0.0, E1*E1 - m1*m1));

    const double E2  = M - E1 - E3;
    const double s13 = M*M + m1*m1 + m2*m2 + m3*m3 - s12 - s23;

    double cosTh13 = 1.0;
    if (p1_mag > 0.0 && p3_mag > 0.0)
    {
        cosTh13 = (2.0 * E1 * E3 + m1*m1 + m3*m3 - s13) / (2.0 * p1_mag * p3_mag);
        cosTh13 = std::max(-1.0, std::min(1.0, cosTh13));
    }
    const double sinTh13 = sqrt(std::max(0.0, 1.0 - cosTh13*cosTh13));

    EvtVector4R p4_0(E1,  p1_mag * sinTh13, 0.0,  p1_mag * cosTh13);
    EvtVector4R p4_1(E2, -p1_mag * sinTh13, 0.0, -(p1_mag * cosTh13 + p3_mag));
    EvtVector4R p4_2(E3,  0.0,              0.0,  p3_mag);

    // Random isotropic 3D orientation so spin-1 polarization / angular correlations remain exact
    const double alpha = EvtRandom::Flat( EvtConst::twoPi );
    const double beta  = acos( EvtRandom::Flat( -1.0, 1.0 ) );
    const double gamma = EvtRandom::Flat( EvtConst::twoPi );
    p4_0.applyRotateEuler( alpha, beta, gamma );
    p4_1.applyRotateEuler( alpha, beta, gamma );
    p4_2.applyRotateEuler( alpha, beta, gamma );

    X->getDaug(0)->init(daughters[0], p4_0);
    X->getDaug(1)->init(daughters[1], p4_1);
    X->getDaug(2)->init(daughters[2], p4_2);

    // Rescale by the cached per-M_X bound _last_bw_ratio_max (with 1e-6 GeV tolerance so
    // pi0's tiny 7.73e-9 GeV width does not invalidate the cache on every event). Because M_X
    // (and the final-state daughter masses) are held fixed across all accept/reject trials of a
    // given event in EvtDecayAmp::makeDecay(), this pure M-only factor cancels identically out of
    // p(s12, s23, Omega | M) while keeping prob / weight <= pol_max uniformly across the full
    // M_X lineshape (for both S-wave and D-wave).
    if (_last_bw_M <= 0.0
        || fabs(M  - _last_bw_M)  > 1.0e-6
        || fabs(m1 - _last_bw_m1) > 1.0e-6
        || fabs(m2 - _last_bw_m2) > 1.0e-6
        || fabs(m3 - _last_bw_m3) > 1.0e-6)
    {
        _last_bw_ratio_max = computeBWRatioMax(M, m1, m2, m3);
        _last_bw_M  = M;
        _last_bw_m1 = m1;
        _last_bw_m2 = m2;
        _last_bw_m3 = m3;
    }
    setWeight(w * _last_bw_ratio_max);
}
