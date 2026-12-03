# Acknowledgment of AI assistance

**Project:** GeoDomeLab 2.0: analysis, stability and fabrication of single-layer geodesic domes
**Course:** CE 7405 Statically Indeterminate Structures, Louisiana State University, Fall 2026 (final project)
**Author:** Jovdat Babazade

## Tool used

Anthropic Claude, accessed through Claude Code, served as an artificial
intelligence (AI) assistant for coding and writing throughout the project, as
the course AI policy permits.

## Scope of the assistance

* **Code.** The assistant wrote most of the Python source code from the
  author's specifications. Each specification defined the scope, the method
  and its equations, the module layout, the files that a task was permitted to
  change, and the tests and tolerances that the code was required to pass.
  This applies to the geometry generator, the assembly of the stiffness and
  geometric stiffness matrices, the load generators and the member checks to
  AISC 360-16 (American Institute of Steel Construction). It also applies to
  the sizing loop, the nonlinear, modal and fabrication modules, the OpenSees
  bridge, the Qt interface and the export functions.
* **Tests and validation scripts.** The assistant wrote the unit tests, the
  hand-calculation scripts that print every step, and the scripts that compare
  the program results with the hand-calculated values and with OpenSees.
* **Review and debugging.** Separate assistant sessions reviewed the code
  for mathematical, interface and validation errors. Every finding was
  reproduced before it was fixed, and each fix is covered by a regression test.
* **Documentation.** The assistant drafted the README, the user guide, the
  theory and validation notes, and this document.

## Independent verification

No result is accepted on the sole basis that the program produced it. Each
feature is checked against a reference that shares no code with the program.
The details are given in [VALIDATION.md](VALIDATION.md), and the references
are summarised below.

| Check | Independent reference |
|---|---|
| Hand calculations, Models A and B | Stiffness method evaluated by hand, in scripts that do not import the program |
| Hand calculations, cases F1 to F10 | Force method, closed-form solutions and AISC 360-16 equations evaluated by hand (temperature, settlement, springs, wind, natural frequencies, snap-through, fabrication angles, member strength) |
| Built-in verification suite | Closed-form solutions, published Class I chord factors, Euler's formula, free bodies by the method of sections, membrane theory |
| Nonlinear equilibrium path | Closed-form solution of the von Mises truss, and published results for the star dome (Greco and Venturini 2006; Iu and Bradford 2012) |
| Independent program | OpenSees: statics, natural modes and the corotational path, including the load factor at the first limit point, and a control run perturbed by 1 part per million (ppm), which the comparison detects. The linear buckling load factor is not compared, because OpenSees has no built-in linear buckling analysis |

Some checks exist because the AI-generated work contained errors.
The following examples illustrate this.

1. The strength of slender round hollow structural sections (HSS) initially
   followed the Q-factor method of AISC 360-10. It now follows the
   effective-area method of AISC 360-16, Section E7.
2. An early "mesh convergence" check compared domes of different frequency.
   Each frequency defines a different structure. The check was therefore
   removed and replaced by method-of-sections and membrane-theory checks.
   The verification suite still solves the 2V, 3V, 4V, 6V and 8V domes under
   the same pressure, but only as a parameter study. Its single check
   requires that the largest displacement does not grow by more than 0.1 %
   from one frequency to the next.
3. The default load combinations initially omitted the combination
   1.2D + 1.6S + 0.5W of ASCE 7-16 (American Society of Civil Engineers) and
   contained no live load combination. A review identified the omission, and
   both were added.
4. Linear buckling was initially reported only for the combination that
   governs the member checks. It is now computed for every strength
   combination, and the lowest load factor is reported.

## Contribution of the author

The author defined the problem and the scope and made the engineering
decisions. These comprise the pin-jointed truss idealisation, the methods, the
case-study loads, the validation structures and their tolerances, and the
choice of OpenSees as the independent program. The author also reviewed the
equations against the course text and the cited references, and accepted or
rejected every change.

## Reproducibility

The following commands reproduce the checks and the case study:

```bash
python run_all_checks.py          # every test, verification and validation step
python run_geodome.py --verify    # the built-in verification suite
python run_geodome.py --demo      # the 6V case study
```
