# Reading guide for the fusion portfolio

For Manav Thompson. Prepared December 2026, with the PPPL High School Summer Internship deadline (March 1, 2027) in mind.

Every source below was checked by opening its publisher page, table of contents, archive record or the document itself in December 2026. Chapter and section numbers come from the publisher's own table of contents unless a line says otherwise.

## How to use this guide

- Each module has three to six sources, in the order to read them: one gentle introduction, one standard textbook chapter, then one or two papers or sets of lecture notes.
- **FREE** means a legal free copy exists at the link given. **LIBRARY** means it is a paid book or paywalled paper: try Lafayette's Skillman Library (SpringerLink, Cambridge Core and AIP access usually come through the college login), interlibrary loan, or ask the author for a copy. No pirate PDF links are given on purpose, even where a search turns them up.
- Reading times assume careful reading with a pencil: about 20 pages per hour for gentle material, about 8 to 10 pages per hour for textbook chapters with equations, and 1 to 3 hours per research paper. Double them if you work the derivations yourself, which is the best use of the time.
- Your PHYS 152 (E&M) background covers everything in the gentle sources. The textbook chapters lean on vector calculus (div, grad, curl in cylindrical coordinates) and, for Landau damping, a little complex analysis; Chen explains the complex-analysis step in words, so start there.

## The core shelf (used across modules)

| Source | Level | Access | Where it is used |
|---|---|---|---|
| F. F. Chen, *Introduction to Plasma Physics and Controlled Fusion*, 3rd ed., Springer 2016 (eBook 2015), doi:10.1007/978-3-319-22309-4 | Gentle textbook | LIBRARY ([Springer page with full contents](https://link.springer.com/book/10.1007/978-3-319-22309-4)) | M3, M4, M6, LD |
| J. P. Freidberg, *Plasma Physics and Fusion Energy*, Cambridge 2007, doi:10.1017/CBO9780511755705 | Standard textbook | LIBRARY ([Cambridge page](https://www.cambridge.org/core/books/plasma-physics-and-fusion-energy/CD7B530D2889F70446F34E14EE0EF703); [free contents PDF](https://assets.cambridge.org/97805217/33175/toc/9780521733175_toc.pdf)) | M1, M3, LD |
| J. P. Freidberg, *Ideal MHD*, Cambridge 2014, doi:10.1017/CBO9780511795046 | Graduate textbook | LIBRARY ([Cambridge page](https://www.cambridge.org/core/books/ideal-mhd/EB82D616B5CBE1748E8D85C9F2ED2ACD)) | M2 |
| J. Wesson, *Tokamaks*, 4th ed., Oxford 2011 | Reference | LIBRARY ([contents PDF at CERN library](https://catalogue.library.cern/legacy/1427009)) | M1, M2, M3, LD |
| C. K. Birdsall and A. B. Langdon, *Plasma Physics via Computer Simulation*, IOP 1991 / CRC reprint | Standard simulation text | LIBRARY ([Taylor & Francis contents](https://www.taylorfrancis.com/books/mono/10.1201/9781315275048/plasma-physics-via-computer-simulation-birdsall-bruce-langdon-langdon)) | M4, M6 |
| R. W. Hockney and J. W. Eastwood, *Computer Simulation Using Particles*, IOP 1988 / CRC reprint | Standard simulation text | LIBRARY ([Taylor & Francis contents](https://www.taylorfrancis.com/books/mono/10.1201/9780367806934/computer-simulation-using-particles-hockney-eastwood)) | M4 |
| I. H. Hutchinson, *Introduction to Plasma Physics* (MIT course notes, 2001, revised 2022) | Lecture notes | **FREE** ([HTML](http://silas.psfc.mit.edu/introplasma), [PDF](http://silas.psfc.mit.edu/introplasma/master.pdf); also [MIT OCW 22.611J, Fall 2003](https://ocw.mit.edu/courses/22-611j-introduction-to-plasma-physics-i-fall-2003/pages/lecture-notes)) | M3, M4, M2 |
| PPPL / ORNL Introduction to Plasma and Fusion Course (the SULI intro course), slides and recorded lectures every June | Lectures for undergraduates | **FREE** ([2025 course](https://suli.pppl.gov/2025/course/), [2026 course](http://suli.pppl.gov/2026/course), older years at suli.pppl.gov/20XX/course) | M1, M3, LD, PPPL prep |

If you buy only one book, buy Chen. If you can borrow a second, borrow Freidberg's *Plasma Physics and Fusion Energy*, which is written for exactly the jump from undergraduate physics to fusion.

---

## Module 1: Build Your Own Tokamak with TokaMaker (free-boundary equilibria)

**1. Columbia Fusion Research Center, "Build Your Own Tokamak" project page and slide deck.** Gentle. **FREE**: [fusion.columbia.edu/build-your-own-tokamak](https://fusion.columbia.edu/build-your-own-tokamak) (links to the slides and the Colab template).
- Why: it is the brief your module answers, and it defines every design metric you report (R₀, a, κ, δ, β_p, l_i, q).
- Time: 45 minutes.

**2. PPPL Intro Course 2025: Clauser, "Tokamaks", and C. Paz-Soldan, "Intro to Fusion".** Gentle video plus slides. **FREE**: [suli.pppl.gov/2025/course](https://suli.pppl.gov/2025/course/) (slides as PDF and PPTX, recordings on Princeton MediaCentral).
- Why: the same course PPPL's own summer students take; Paz-Soldan (Columbia) is a co-author of the TokaMaker paper, so the vocabulary will match your module closely.
- Time: 2 hours for both talks.

**3. Freidberg, *Plasma Physics and Fusion Energy*, Ch. 11 "MHD: macroscopic equilibrium", §11.4 to §11.7 (pp. 258 to 292).** Standard textbook. LIBRARY.
- Why: §11.4 is a qualitative picture of equilibrium and §11.7 "Toroidal force balance" explains the hoop force and why a tokamak needs a vertical field from PF coils, which is what TokaMaker's coil currents are doing.
- Time: 4 hours. Shortcut: Wesson, *Tokamaks* 4th ed., §3.1 to §3.8 (pp. 102 to 119), 2 to 3 hours.

**4. C. Hansen, I. G. Stewart, D. Burgess, M. Pharr, S. Guizzo, F. Logak, A. O. Nelson and C. Paz-Soldan, "TokaMaker: An open-source time-dependent Grad-Shafranov tool for the design and modeling of axisymmetric fusion devices", *Computer Physics Communications* 298, 109111 (2024).** Primary paper. **FREE** (CC BY): [arXiv:2311.07719](https://arxiv.org/abs/2311.07719); journal doi:10.1016/j.cpc.2024.109111.
- Why: the paper behind the code you ran. Read §1, §2.3 (fixed vs free-boundary conditions), §3.1 (single-point equilibria, the mode BYOT uses) and §4.1.2 (their own Solov'ev test, which links straight to Module 2). Skip the finite-element algebra in §2.1 on a first pass.
- Time: 1.5 hours.

**5. Open FUSION Toolkit documentation, TokaMaker examples.** Code documentation. **FREE**: [TokaMaker examples index](https://openfusiontoolkit.github.io/OpenFUSIONToolkit/docs/v26.6/doc_gs_main.html).
- Why: the "Baseline L-mode scenario in ITER" example is the grown-up version of your ITER run, and "Vertical stability in CUTE for different elongations" shows the elongation and vertical-stability trade-off in working code.
- Time: 1 hour.

**6. MIT OCW 22.615 (Freidberg, Spring 2007), Lecture 12 "PF Design I: The Plasma".** Lecture notes. **FREE**: [22.615 lecture notes page](https://ocw.mit.edu/courses/22-615-mhd-theory-of-fusion-systems-spring-2007/pages/lecture-notes).
- Why: a short, practical explanation of how poloidal field coils centre and shape the plasma, which is the design problem underneath BYOT.
- Time: 1 hour. Optional.

---

## Module 2: Fixed-boundary Grad-Shafranov solver, Solov'ev validation, shaping

**1. MIT OCW 22.615, Lecture 5 "The screw pinch and the Grad-Shafranov equation" and Lecture 6 "The safety factor and the ohmic tokamak".** Gentle lecture notes. **FREE**: [22.615 lecture notes page](https://ocw.mit.edu/courses/22-615-mhd-theory-of-fusion-systems-spring-2007/pages/lecture-notes).
- Why: Freidberg derives the Grad-Shafranov equation step by step in class-note form and then defines q, the two things your solver computes.
- Time: 1.5 hours. Free alternative: Hutchinson notes §4.9 to §4.10 "Toroidal Equilibrium".

**2. Freidberg, *Ideal MHD* (2014), Ch. 6 "Equilibrium: two-dimensional configurations" (pp. 123 to 222): §6.2 derivation of the Grad-Shafranov equation, §6.3 plasma parameters and figures of merit (β, kink safety factor, q on axis), §6.6 "Exact solutions to the Grad-Shafranov equation (standard and spherical tokamaks)", including §6.6.4 "The equilibrium β limit" and the ITER and NSTX examples in §6.6.6 to §6.6.7.** Standard textbook (graduate level, but §6.2, §6.3 and §6.6 are readable with PHYS 152 E&M). LIBRARY.
- Why: §6.6 is the textbook version of the Cerfon-Freidberg solution you validate against, written by one of its authors, with exactly the shaping cases (ITER, a spherical tokamak) your scans explore.
- Time: 5 hours for those sections. Shortcut: Wesson §3.3 to §3.7 (Grad-Shafranov equation, q, β, large aspect ratio, Shafranov shift; pp. 105 to 117), 2 hours.

**3. A. J. Cerfon and J. P. Freidberg, "'One size fits all' analytic solutions to the Grad-Shafranov equation", *Physics of Plasmas* 17, 032502 (2010).** Primary paper. LIBRARY (AIP, doi:10.1063/1.3328818). An author-uploaded copy is linked from the paper's [ResearchGate page](https://www.researchgate.net/publication/234959741_One_size_fits_all_analytic_solutions_to_the_Grad-Shafranov_equation), and the same solutions with more detail are in Cerfon's 2010 MIT PhD thesis, **FREE** on [MIT DSpace](https://dspace.mit.edu/entities/publication/e44e7223-612e-48c7-b4b4-5ff6d3a4c0d2).
- Why: your validation target. Section II gives the Solov'ev polynomial basis and the boundary-fitting recipe for any R₀, a, κ, δ and X-point.
- Time: 2 hours.

**4. O. Sauter, "Geometric formulas for system codes including the effect of negative triangularity", *Fusion Engineering and Design* 112, 633 to 645 (2016).** Primary paper. Author reprint **FREE** from [Sauter's EPFL page](https://crppwww.epfl.ch/~sauter/neoclassical) (listed there as ref. [9]); [EPFL Infoscience record](https://infoscience.epfl.ch/entities/publication/f1868213-dbd0-4f26-8b55-a673f26cfe91), doi:10.1016/j.fusengdes.2016.04.033.
- Why: gives the standard boundary shape R(θ), Z(θ) with κ, δ and squareness, plus q95 and trapped-fraction formulas that include triangularity of either sign. Use it to check your q95 vs κ and δ scans against a published fit.
- Time: 1.5 hours.

---

## Module 3: Guiding-centre and full orbits; passing vs banana orbits; trapped fraction

**1. Chen, 3rd ed., Ch. 2 "Single-Particle Motions": §2.2 Uniform E and B fields, §2.3 Nonuniform B field (§2.3.1 grad-B drift, §2.3.2 curvature drift, §2.3.3 magnetic mirrors), §2.7 Summary of guiding center drifts, §2.8.1 the first adiabatic invariant μ (pp. 19 to 44).** Gentle textbook. LIBRARY. Free alternatives: Hutchinson notes Ch. 2 (§2.5 "Toroidal confinement of single particles", §2.6 "The mirror effect"), and the PPPL 2025 lecture "Single Particle Motion" (LeViness) at [suli.pppl.gov/2025/course](https://suli.pppl.gov/2025/course/).
- Why: everything M3 integrates (gyration, E×B, grad-B and curvature drifts, mirror force, μ conservation) explained with pictures before any toroidal geometry.
- Time: 3 hours.

**2. Wesson, *Tokamaks* 4th ed., §3.10 "Particle orbits", §3.11 "Particle trapping", §3.12 "Trapped particle orbits" (pp. 120 to 128); then §4.6 "Banana regime transport" and §4.9 "Bootstrap current" (pp. 153 to 168).** Standard reference. LIBRARY.
- Why: the canonical short derivation of passing vs trapped orbits from conservation of μ, energy and toroidal canonical momentum, which is exactly what M3 checks numerically; §4.9 connects bananas to bootstrap current.
- Time: 3 hours. Alternative: Freidberg, *Plasma Physics and Fusion Energy*, Ch. 8, §8.5 to §8.10 (pp. 151 to 179).

**3. R. Fitzpatrick, *Plasma Physics* online notes (University of Texas at Austin), section "Trapped and Passing Particles".** Lecture notes. **FREE**: [farside.ph.utexas.edu, Trapped and Passing Particles](https://farside.ph.utexas.edu/teaching/plasma1/Fusionhtml/node27.html).
- Why: derives the simple trapped fraction f_t = √(2ε) and the banana width ρ_b = √2 qρ/√ε in a few pages, which are the two numbers you compare your orbit statistics to.
- Time: 1 hour.

**4. H. Qin, S. Zhang, J. Xiao, J. Liu, Y. Sun and W. M. Tang, "Why is Boris algorithm so good?", *Physics of Plasmas* 20, 084503 (2013).** Primary paper (short). **FREE** as PPPL report [PPPL-4872](https://bp-pub.pppl.gov/pub_report/2013/PPPL-4872.pdf); journal doi:10.1063/1.4818428.
- Why: a PPPL paper explaining why the Boris pusher you use for full orbits keeps energy errors bounded over millions of gyrations (it preserves phase-space volume).
- Time: 30 to 45 minutes.

**5. Y. R. Lin-Liu and R. L. Miller, "Upper and lower bounds of the effective trapped particle fraction in general tokamak equilibria", *Physics of Plasmas* 2, 1666 (1995).** Primary paper (3 pages). LIBRARY (doi:10.1063/1.871315; [INIS record](https://inis.iaea.org/records/wpdj2-09f28)).
- Why: the standard formula for the flux-surface-averaged trapped fraction that codes actually use; it explains why your orbit-counting estimate (near √(2ε)) differs from the 1.46√ε quoted in neoclassical theory.
- Time: 30 minutes.

---

## Module 4: 1D electrostatic PIC (two-stream, Landau damping, warm beams, quiet start)

**1. P. Mocz, "Create Your Own Plasma PIC Simulation (With Python)", 2020.** Gentle code walk-through. **FREE** code and README: [github.com/pmocz/pic-python](https://github.com/pmocz/pic-python); the [write-up on Medium](https://medium.com/swlh/create-your-own-plasma-pic-simulation-with-python-39145c66578b) is behind Medium's member wall.
- Why: a 1D two-stream PIC in about a hundred lines of vectorized Python; a good sanity check against your own code's structure.
- Time: 45 minutes.

**2. Chen, 3rd ed., §6.6 "Two-Stream Instability" (pp. 198 to 202); Ch. 7: §7.4 "Plasma Oscillations and Landau Damping", §7.5 "The Meaning of Landau Damping", §7.6 "A Physical Derivation of Landau Damping", §7.7 "BGK and Van Kampen Modes", §7.9.1 "The Plasma Dispersion Function" (pp. 224 to 251).** Gentle textbook. LIBRARY. Free alternative: Hutchinson notes §5.8 "Two Stream Instability" and §5.9.1 to §5.9.6 (Vlasov equation, Landau's approach, solving the dispersion relation, physical picture).
- Why: the clearest physical explanation of Landau damping in print (the surfer picture in §7.6), plus the cold two-stream dispersion relation your growth rates should match.
- Time: 4 hours.

**3. Birdsall and Langdon, Ch. 4 "Introduction to the Numerical Methods Used" and Ch. 5 "Projects for ES1": §5-6 to §5-9 (two-stream instability: linear analysis, approximate nonlinear analysis, project, selected results) and §5-15 "Landau Damping"; then Ch. 8 "Effects of the Spatial Grid", §8-13 (nonphysical instabilities caused by the grid); Ch. 16 "Particle loading, injection; boundary conditions" for quiet start.** Standard simulation text. LIBRARY.
- Why: M4 is, in effect, a modern ES1. Chapter 5 sets the exact projects you ran and tells you what result to expect, and §8-13 explains the finite-grid heating you must avoid.
- Time: 6 to 8 hours for all of it; 2 hours for §5-6 to §5-9 alone.

**4. Hockney and Eastwood, Ch. 2 "A One-Dimensional Plasma Model" (§2-2 discretization, §2-3 numerical algorithms, §2-4 computer experiments including §2-4-5 "The Two-Stream Instability"; pp. 24 to 43).** Standard simulation text. LIBRARY.
- Why: the shortest complete derivation of a 1D particle-mesh plasma code, from superparticles to charge assignment to energy-conservation tests.
- Time: 2 hours.

**5. J. M. Dawson, "Particle simulation of plasmas", *Reviews of Modern Physics* 55, 403 to 447 (1983).** Primary review. LIBRARY (doi:10.1103/RevModPhys.55.403; [ADS record](https://ui.adsabs.harvard.edu/abs/1983RvMP...55..403D)).
- Why: the founder of the field explaining why particle simulation works, what noise and finite-size particles do, and what it has taught physicists; good for talking to a PPPL mentor about the method's limits.
- Time: 3 hours (skim the applications sections).

---

## Module 6: 2D electrostatic PIC with a magnetic field (upper hybrid, oblique beam instability)

**1. Chen, 3rd ed., §4.9 "Electrostatic Electron Oscillations Perpendicular to B" (pp. 96 to 102) and §4.11 "The Lower Hybrid Frequency".** Gentle textbook. LIBRARY.
- Why: derives ω_UH² = ω_pe² + ω_ce² in the cold-fluid picture and explains physically why both forces add, which is the peak your 2D spectrum should show.
- Time: 1.5 hours.

**2. Birdsall and Langdon, Ch. 4, §4-3 "Newton-Lorentz force; three-dimensional v × B integrator" and §4-4 "Implementation of the v × B rotation"; Ch. 5, §5-5 "Hybrid Oscillations; Project" and §5-13 to §5-14 "Beam Cyclotron Instability"; Ch. 14 "Electrostatic Programs in Two and Three Dimensions" (§14-2 an overall 2d electrostatic program, §14-3 Poisson's equation solutions, §14-5 doubly periodic model).** Standard simulation text. LIBRARY.
- Why: the Boris-type rotation, the magnetized "hybrid oscillation" test that is your upper-hybrid check, a magnetized beam instability, and the 2D periodic field solver, all in one book.
- Time: 5 hours.

**3. A. Bret, L. Gremillet and M. E. Dieckmann, "Multidimensional electron beam-plasma instabilities in the relativistic regime", *Physics of Plasmas* 17, 120501 (2010).** Primary review. LIBRARY (doi:10.1063/1.3514586; [OSTI record with abstract](https://www.osti.gov/biblio/21532061)).
- Why: the standard review of oblique beam-plasma modes and how they compete with parallel two-stream and filamentation modes in 2D. Caveat: it is relativistic, electromagnetic and unmagnetized, so read the cold-fluid sections for the geometry of oblique modes and do not expect its growth rates to match your non-relativistic, electrostatic, magnetized runs.
- Time: 2 hours for the early sections; it is long.

**4. Qin et al. 2013, "Why is Boris algorithm so good?"** (see Module 3, item 4). **FREE** as PPPL-4872.
- Why: M6 also pushes particles in a magnetic field, so the same argument about long-time accuracy applies; it is also a natural thing to ask a PPPL computational mentor about.
- Time: already counted in M3.

---

## Interactive D-T Lawson diagram (0D power balance, Bosch-Hale reactivity)

**1. PPPL Intro Course 2025: C. Paz-Soldan, "Intro to Fusion" (slides and video).** Gentle. **FREE**: [slides PDF](https://suli.pppl.gov/2025/course/2025-06%20SULI_intro.pdf), course page [suli.pppl.gov/2025/course](https://suli.pppl.gov/2025/course/).
- Why: walks through cross sections, ignition, breakeven, Q and the triple-product progress chart (credited to Wurzel and Hsu) in the order your diagram presents them.
- Time: 1 hour (shared with Module 1 if already watched). Also gentle: Chen §10.2 "Fusion Energy" and §10.2.1 "Magnetic Fusion" (pp. 356 to 386).

**2. Freidberg, *Plasma Physics and Fusion Energy*, Ch. 3 "Fusion power generation" (§3.3 reaction rate, §3.4 distribution functions, fusion cross sections and fusion power density, §3.5 radiation losses; pp. 42 to 56) and Ch. 4 "Power balance in a fusion reactor" (§4.2 to §4.6, pp. 60 to 74).** Standard textbook. LIBRARY.
- Why: Chapter 4 is exactly a 0D power balance; it derives the ignition and Q curves your diagram draws and is careful about what "0-D" throws away. Appendix A derives ⟨σv⟩.
- Time: 4 hours. Shortcut: Wesson §1.2 to §1.5 (fusion reactions, thermonuclear fusion, power balance, ignition; pp. 3 to 13), 1.5 hours.

**3. J. D. Lawson, "Some criteria for a power producing thermonuclear reactor", *Proceedings of the Physical Society B* 70, 6 (1957).** Primary paper (short). LIBRARY (doi:10.1088/0370-1301/70/1/303; [OSTI record](https://www.osti.gov/biblio/4381093)).
- Why: the original argument, only a few pages long; you will see that Lawson's criterion was about pulsed systems and wall-to-fuel energy recovery, which is a good talking point.
- Time: 45 minutes.

**4. H.-S. Bosch and G. M. Hale, "Improved formulas for fusion cross-sections and thermal reactivities", *Nuclear Fusion* 32, 611 to 631 (1992); erratum *Nuclear Fusion* 33, 1919 (1993).** Primary paper. LIBRARY (doi:10.1088/0029-5515/32/4/I07; [IOP page](https://iopscience.iop.org/article/10.1088/0029-5515/32/4/I07)).
- Why: the source of the reactivity fit in your code. Read the introduction and Section 5 on the Maxwellian-reactivity parametrization: the coefficients are in Table VII (for T(d,n)⁴He the fit is valid for 0.2 to 100 keV, within about 0.25%), and Table VIII lists reactivity values you can test your code against.
- Time: 1.5 hours.
- Quick independent check: PlasmaPy's `fusion_reactivity` function implements the same Bosch-Hale fit and its documentation shows 1.136 × 10⁻²² m³/s for D-T at 10 keV (**FREE**, [PlasmaPy docs](https://docs.plasmapy.org/en/latest/api/plasmapy.formulary.fusion.fusion_reactivity.html)).

**5. S. E. Wurzel and S. C. Hsu, "Progress toward fusion energy breakeven and gain as measured against the Lawson criterion", *Physics of Plasmas* 29, 062103 (2022).** Primary review. **FREE** (open access): [journal page](https://pubs.aip.org/aip/pop/article/29/6/062103/2847827/Progress-toward-fusion-energy-breakeven-and-gain), [arXiv:2105.10954](https://arxiv.org/abs/2105.10954).
- Why: the modern reference for everything on your diagram. Read §III (III.1 ideal ignition temperature through III.8 engineering gain) for the derivations and definitions of Q_fuel, Q_sci and Q_eng, and Figs. 2 and 3 for where real experiments sit. Its Table 3 gives the ideal D-T ignition triple product, about 2.9 × 10²¹ keV s m⁻³ at 14 keV, which your diagram should reproduce. The paper's reference list also points to the authors' plotting code on GitHub (swurzel/lawson-criterion-paper), which I did not open separately.
- Time: 3 hours.

---

## A minimum path before March 1 (about 20 hours)

If time is short, this set covers every module at a level you can defend in an interview:

1. PPPL 2025 intro course: Paz-Soldan "Intro to Fusion", Clauser "Tokamaks", LeViness "Single Particle Motion" (3 hours, free).
2. Chen §2.2 to §2.8.1, §4.9, §6.6, §7.4 to §7.6 (6 hours).
3. Wesson §3.3 to §3.7 and §3.10 to §3.12 (3 hours).
4. Wurzel and Hsu §III (3 hours, free).
5. TokaMaker paper §1, §3.1, §4.1.2 and Cerfon and Freidberg §II (2.5 hours, TokaMaker free).
6. Birdsall and Langdon §5-6 to §5-9 and §5-15 (2 hours).

## Notes on verification

- Chen section numbers and pages were read from Springer's own front-matter PDF; Freidberg (both books), Birdsall and Langdon, Hockney and Eastwood and Wesson contents came from the publishers' or library catalogue contents listings.
- Wesson page numbers are for the 4th edition (2011); the 3rd edition (2004) uses the same section numbers with pages shifted by a few.
- MIT OCW course 22.612 was not checked; 22.611J (Introduction to Plasma Physics I) and 22.615 (MHD Theory of Fusion Systems) were, and 22.615 fits Modules 1 and 2 better.
- Birdsall and Langdon section numbers inside Chapter 16 (quiet start) were not visible in the listing I could open, so that line cites the chapter only.
