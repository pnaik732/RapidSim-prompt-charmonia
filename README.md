# RapidSim-prompt-charmonia


Code used to generate $D^{0} \overline{D}{}^{0}$ decays coming from prompt $\psi(3770)$ and $\chi_{c1}(3872)$ states within RapidSim (LHCb fast pseudo-detector simulation), from 14 TeV $pp$ collisions.

The code was used in the paper "Novel correlated $D^{0} \overline{D}{}^{0}$ systems for $c/b$ physics and tests of $T/CPT$"
- [JHEP 03 (2023) 038](https://doi.org/10.1007/JHEP03%282023%29038) 
- [arXiv:2102.07729 [hep-ph]](https://doi.org/10.48550/arXiv.2102.07729)

<br>

I used RapidSim to generate these decays (unfortunately it is hard to tell exactly which version, as of 2026 the CMakeLists.txt file continues to say 1.4.0 even though the version numbers have since advanced; based on a search through RapidSim git commits though, I believe it is RapidSim tagged v1.5). 

However, I changed `src/RapidParticleData.cc` and `src/RapidParticleData.h` to allow for a uniform (UNI) $D^{0} \overline{D}{}^{0}$ distribution to be produced, and I changed `config/particles.dat` to setup the $\chi_{c1}(3872)$  and $\psi(3770)$ and UNI particle parameters. Merge the changes into your version of RapidSim carefully, and don't forget to re-compile! <br>

I also added a ROOT file with a new 2D transverse momentum ($p_T$) and pseudorapidity ($\eta$) histogram for prompt charmonia. For near-threshold charmonia the decay dictates, that in the measurement frame, the particles in the $D^{0} \overline{D}{}^{0}$ system will move approximately colinearly; thus the new ROOT file was generated using `doubler.C` which took the included FONLL charmed meson transverse momentum and pseudorapidity distributions, and simply extended them to represent low-mass charmonium by simply doubling the transverse momenta generated, while maintaining the pseudorapidity (`LHCx14.root`). <br>

These changed and new files have been uploaded to this git repository (in the RapidSim directory), and are needed to generate RapidSim MC using the decay and config files provided in the `psi*`, `X*`, and `DDbBackground` directories. 

<br>

In addition to uniform ("PHSP", in quotes because this neglects spin) and $D^{ * } \overline{D}, D \overline{D}^{ * }$ (VVS) decay models, a $\chi_{c1}(3872) \to D^{0} \overline{D}{}^{0} \pi^0$ amplitude (Dalitz plot) decay model is used in the paper. The model (.cpp and .hh) and files used to test the model (including a modified version of `evt.pdl`) can be found in the EvtGen directory of this git repository. I used EvtGen `R01-07-00`. Note that you will have to carefully place the model files and also book the model by editing `EvtModelReg.cpp` in your installation of EvtGen. Don't forget to re-compile!

There are some subdirectories where there is code that can be compiled with `scons`. Three of these should run EvtGen once the model is installed and can make a tuple, plots etc. The other does not use EvtGen but instead uses qft++, as a cross check of the EvtGen tensor implementation of the spin factors. `MakePlots_2026` is the up-to-date test/plotting suite for testing the EvtGen model.

In arXiv:2102.07729, I mention very briefly the lack of arbitrary phases between $D^{ * } \overline{D}$ and $D \overline{D}{}^{ * }$ in $\chi_{c1}(3872) \to D^{0} \overline{D}{}^{0} \pi^0$, based on some comments and equations referenced that appear earlier in the note. However, the phase convention between the states depends on how one defines the result of applying the operator C upon the $D^0$ and $D^{*0}$ states.

In Appendix B.1 of arXiv:2102.07729, I define the amplitude formalism used in terms of B-W propagators, barrier factors, and spin factors. There is some discussion of spin projection operators toward Eq. (B.7). Appendix B.2 draws on the generic setup from Appendix B.1 and defines an amplitude model of $\chi_{c1}(3872) \to D^{0} \overline{D}{}^{0} \pi^0$. Note that this model includes both Spin 0 and Spin 2 possibilities for the $D^{ * } D$ orbital angular momentum. (Spin 2 in principle should be suppressed due to limited extra energy in the $\chi_{c1}(3872) \to D^{0} \overline{D}{}^{0} \pi^0$ system.)

**Important Note on the $\chi_{c1}(3872) \to D^0\overline{D}^0\pi^0$ amplitude code (updated 7/8 December 2026)**:
While the paper describes the construction of the amplitude model well, a $C$-parity bug was identified in the `EvtXtoD0D0Bpi0` model implementation **in the v1 release/tag** (also used to generate the "Model" plots in arXiv:2102.07729):

* *What the bug was:* Cyclic momentum subtraction in `q4_` combined with spatial 3-momentum negation in `p4_*_swap` produced an unphysical $C = -1$ state rather than the intended $C = +1$ configuration, with compensating signs masking the issue in earlier checks.
* *Impact on arXiv:2102.07729:* This bug does not affect the crucial physics conclusions of the paper, thus an erratum is not provided.
* *Code status:* The improved code fixing the $C = +1$ symmetry --- along with comments documenting the changes and preserving the previous logic for reference --- was since updated in the repository (v2 release/tag).
The uncorrected code has been relegated to the v1 release/tag.

Information on subsequent v3/v3.1 release model optimizations (analytical initProbMax(), Breit–Wigner importance sampling) and deterministic Model-PDF / MC-overlay validation can be found on the Releases page of this repository.

Thanks to Ho Sang Lee for developing an alternate $\chi_{c1}(3872) \to D^0\overline{D}^0\pi^0$ model which helped to reveal this bug. Thanks also to Jeremy Dalseno for detailed discussions about spin in decay amplitudes and the use of EvtGen.

<br>

All output `*.root` and `*.pdf` files after running RapidSim and/or EvtGen have been removed to limit the size of this git repository. However log files still remain, where available.

RapidSim 
- [Paper](https://arxiv.org/abs/1612.07489)
- [Web page](https://github.com/lhcb/RapidSim)

EvtGen (download only if needed, as now "included" with RapidSim)
- [Paper](https://evtgen.hepforge.org/doc/EvtGenGuide.pdf) 
- [Web page](https://evtgen.hepforge.org/) 

qft++
- [Paper](https://arxiv.org/pdf/0805.2956) 
- [Web page](https://github.com/jdalseno/qft) 

<br>

Information about `scons`: https://scons.org/
