# RapidSim-prompt-charmonia

Code used to generate D0 anti-D0 decays coming from prompt $\psi(3770)$ and $\chi_{c1}(3872)$ states in RapidSim (LHCb pseudo-detector simulation), from 14 TeV pp collisions.

The code was used in the paper: <br>
"Novel correlated D0 anti-D0 systems for c/b physics and tests of T/CPT" <br>
JHEP 03 (2023) 038 / arXiv:2102.07729 [hep-ph] <br>
https://doi.org/10.1007/JHEP03%282023%29038 / https://doi.org/10.48550/arXiv.2102.07729 

I used RapidSim to generate these decays (unfortunately it is hard to tell exactly which version, as of 2026 the CMakeLists.txt file continues to say 1.4.0 even though the version numbers have since advanced; based on a search through [RapidSim](https://github.com/lhcb/RapidSim) git commits though, I believe it is RapidSim tagged v1.5). <br>
However I changed src/RapidParticleData.cc and src/RapidParticleData.h to allow for a Uniform (UNI) D0 anti-D0 distribution to be produced, and I changed config/particles.dat to setup the $\chi_{c1}(3872)$  and $\psi(3770)$ and UNI particle parameters. <br>
I also added a ROOT file with a new pT and pseudorapidity histogram for prompt charmonia. For near-threshold charmonia the decay dictates, that in the measurement frame, the particles in the D0 anti-D0 system will move approximately colinearly; thus the new ROOT file was generated using doubler.C which took the included FONLL charmed meson transverse momentum and pseudorapidity distributions, and simply extended them to represent low-mass charmonium by simply doubling the transverse momenta generated, while maintaining the pseudorapidity (LHCbx14.root). <br>
These changed and new files have been uploaded to this git repository (in the RapidSim directory), and are needed to generate RapidSim MC using the decay and config files provided in the psi*, X*, and DDbBackground directories.

In addition to uniform and $D\*D$ (VVS) decay models, a $\chi_{c1}(3872) \to D^{0} \overline{D}{}^{0} \pi^0$ decay model used in the paper, and files used to test the model, can be found in the EvtGen directory of the repository. I used EvtGen R01-07-00. There are some subdirectories where there is code that can be compiled with scons. Two of these should run EvtGen once the model is installed and can make a tuple, plots etc. The other does not use EvtGen but instead uses qft++. 

In my paper (arXiv:2102.07729, above), I mention very briefly the lack of arbitrary phases between D\*D and DD\* in $\chi_{c1}(3872) \to D^{0} \overline{D}{}^{0} \pi^0$ , based on some comments and equations referenced that appear earlier in the note. 

In Appendix B.1 of arXiv:2102.07729, I define the amplitude formalism used in terms of B-W propagators, barrier factors, and spin factors. There is some discussion of spin projection operators toward Eq. (B.7). Appendix B.2 draws on the generic setup from Appendix B.1 and defines an amplitude model of $\chi_{c1}(3872) \to D^{0} \overline{D}{}^{0} \pi^0$ . Note that this model includes both Spin 0 and Spin 2 possibilities for the D*D orbital angular momentum. (Spin 2 in principle though should be suppressed due to limited extra energy in the system.)

All output .root and .pdf files after running RapidSim and/or EvtGen have been removed to limit the size of this git repository. However log files still remain, where available.

RapidSim page: https://github.com/lhcb/RapidSim <br>
EvtGen page (if needed, now "included" with RapidSim): https://evtgen.hepforge.org/ <br>
qft++ page: https://github.com/jdalseno/qft

see the references list in arXiv:2102.07729 [hep-ph] <br>
https://doi.org/10.48550/arXiv.2102.07729 <br>
for publications with more information about RapidSim, EvtGen, and qft++.

Info about scons: https://scons.org/
