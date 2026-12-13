#ifndef EvtXtoD0D0Bpi0_HH
#define EvtXtoD0D0Bpi0_HH

#include <string>

#include "EvtGenBase/EvtDecayAmp.hh"
#include "EvtGenBase/EvtComplex.hh"
#include "EvtGenBase/EvtVector4C.hh"
#include "EvtGenBase/EvtTensor4C.hh"

class EvtParticle;

class EvtXtoD0D0Bpi0 : public EvtDecayAmp
{
  public:

    virtual std::string getName()
    { return "X_D0D0BPI0"; }

    virtual EvtDecayBase* clone()
    { return new EvtXtoD0D0Bpi0; }

    virtual void init();

    // You only need to initProbMax for production MC
    // Otherwise it is determined automatically (but to limited, non-repeatable accuracy)
    // You can control this below in model options
    //
    // For the physical model (D0antiDst0_ON = 1), decay() rescales the doubly-symmetrized
    // swap_ON = 1 amplitude by 1/sqrt(2) so swap_ON = 0 and swap_ON = 1 output the exact
    // same raw amplitude (A1 + A2)/sqrt(2) and |M|^2, sharing one tuned initProbMax() value
    // (which also safely covers single-band D0antiDst0_ON = 0, swap_ON = 0 without clipping).
    //
    virtual void initProbMax();

    virtual void decay( EvtParticle *X );

    // Evaluate the spin-1 amplitude components (amp_0, amp_1, amp_2) along (eps0, eps1, eps2)
    // for given daughter 4-momenta (D0, pi0, anti-D0) in the X rest frame (with parent mass m_X).
    // Pass suppressPrint = true during external PDF grid evaluations to suppress nEvt debug prints.
    void computeAmplitudes( const double m_X,
                            const EvtVector4R& p4_D0,
                            const EvtVector4R& p4_pi0,
                            const EvtVector4R& p4_antiD0,
                            const EvtVector4C& eps0,
                            const EvtVector4C& eps1,
                            const EvtVector4C& eps2,
                            EvtComplex& amp_0,
                            EvtComplex& amp_1,
                            EvtComplex& amp_2,
                            const bool suppressPrint = false );

    double getPol0() const { return _pol0; }
    double getPol1() const { return _pol1; }
    double getPol2() const { return _pol2; }
    double getMX() const { return _M_X; }
    double getMD0() const { return _M_D0; }
    double getMpi0() const { return _M_pi0; }
    double getMantiD0() const { return _M_antiD0; }
    void getDalitzLimits( double s12, double M, double m1, double m2, double m3,
                          double& s23_min_out, double& s23_max_out ) const
    { dalitzPlotLimits(s12, M, m1, m2, m3, s23_min_out, s23_max_out); }

    double Breakup( const double& m12, const double& m1, const double& m2 );
    double Barrier( const int Spin, const double& d , const double& q_ab, const double& q_r );
    double Barrier( const int Spin, const double& d , const double& q_ab );
    double BarrierHQ( const int Spin, const double& d , const double& q_ab );
    double BarrierHQ( const int Spin, const double& d , const double& q_ab, const double& q_r );
    double Gamma( const double& GammaR, const double& mab , const double& mr, const double& p_mab, const double& p_mr, const double& BWbf, const double& J );
    EvtTensor4C P1( const EvtVector4R& p4 );
    EvtVector4C L1( const EvtVector4R& p4, const EvtVector4R& q4);
    EvtTensor4C L2( const EvtVector4R& p4, const EvtVector4R& q4);

    unsigned long int nEvt = 0; // current event
    unsigned int nPrintEvt = 5; // print extra information for the first nPrintEvt events
    
    // model options
    const double D0antiDst0_ON = 1; // must be 1 (turn D antiD* resonance on, default) or 0 (off) --- double type as it multiplies an EvtComplex amplitude
    const double swap_ON = 0; // must be 0 (turn swap off, default) or 1 (turn swap on; requires D0antiDst0_ON = 1) --- double type as it multiplies an EvtComplex amplitude
    const int initProbMax_ON = 1; // 1: compute analytical probMax (default); 0: fall back to EvtGen auto-probing
    // Breit-Wigner Importance Sampling toggle
    // 1: sample 3-body kinematics from a 2-channel D*0 / anti-D*0 Breit-Wigner mixture + flat floor
    //    and pass the exact proposal weight to EvtDecayAmp::setWeight() so the narrow poles cancel
    //    in prob / weight (dramatically faster without changing the physics or Dalitz distribution).
    // 0: use EvtGen's default flat 3-body phase space initializePhaseSpace().
    const int bwImportanceSampling_ON = 1;
    
    // Set radial parameters for chi_c1(3872) decay and D* decay Blatt-Weisskopf barrier factors
    const double r_X   = 1.5; // [hbar c / Gev] (use same as J/psi in PhysRevD.95.072007)
    const double r_Dst = 1.5; // [hbar c / Gev]

  private:
    // Constants cached once in init() to avoid repeated PDL/trig/breakup overhead per trial
    EvtComplex _as, _ap, _ad;
    bool _hasS = false;
    bool _hasD = false;

    double _pol0 = 0.0, _pol1 = 0.0, _pol2 = 0.0;
    double _sqrtPol0 = 0.0, _sqrtPol1 = 0.0, _sqrtPol2 = 0.0;

    double _M_X = 0.0, _M_D0 = 0.0, _M_pi0 = 0.0, _M_antiD0 = 0.0;
    double _M_Dst0 = 0.0, _M_antiDst0 = 0.0;
    double _M2_Dst0 = 0.0, _M2_antiDst0 = 0.0;
    double _G_Dst0 = 0.0, _G_antiDst0 = 0.0;

    double _q0_Dst0 = 0.0, _q0_antiDst0 = 0.0;
    double _B1_R0_Dst0 = 1.0, _B1_R0_antiDst0 = 1.0;

    double _res_norm = 1.0, _swap_norm = 1.0, _double_sym_norm = 1.0;

    static constexpr double _bw_p_flat_S = 0.25; // flat floor fraction when S-wave is active (S or S+D)
    static constexpr double _bw_p_flat_D = 0.50; // flat floor fraction for pure D-wave (q_X^4 suppresses the pole near threshold)
    double _last_bw_M = -1.0;
    double _last_bw_m1 = -1.0;
    double _last_bw_m2 = -1.0;
    double _last_bw_m3 = -1.0;
    double _last_bw_ratio_max = 1.0;
    void dalitzPlotLimits( double s12, double M, double m1, double m2, double m3, double& s23_min_out, double& s23_max_out ) const;
    double computeBWRatioMax( double M_X, double m1, double m2, double m3 );
    void initializeBWPhaseSpace( EvtParticle *X );
};

#endif //EvtXtoD0D0Bpi0_HH
