# Quartic power series over F_5 and a conjecture of Lasjaunias and Yao

**Guo-Niu Han**, December 25, 2026

**Status: draft (December 2026).** The proofs have not yet been fully checked by the
author; this will be done before journal submission. The results and proofs were
first written with the help of the AI assistant Claude (see the section "Use of AI"
of the paper).

## Abstract

Lasjaunias and Yao described a large family of hyperquadratic power series over
finite fields of odd characteristic whose continued fractions have all their
partial quotients of degree one. They conjectured that every hyperquadratic power
series with this property comes from their family by a linear fractional
transformation and an affine change of variable. We give counterexamples.

Over F_5, the four roots of X^4 = (T+1)(T^2+T+1)^2/T, and those of fifteen
similar quartic equations, have all their partial quotients of degree one. They do
not come from the family of Lasjaunias and Yao. For a hyperquadratic power series
α of degree at least 3, the degree of the determinant of the primitive matrix M in
α^r = M(α) is invariant under these transformations. It equals r−1 in their family,
and 3(r−1)/2 or 5(r−1)/2 here.

The proof that the partial quotients have degree one uses a finite transducer. It
reads the continued fraction of α and writes it again, five partial quotients for
each one read. It also shows that the sequence of partial quotients is 5-automatic.
As an application, the Hankel determinants of the Mahler products
∏_{k≥0} ρ(x^{5^k}), for the corresponding polynomials ρ ∈ Z[x], are all prime to 5.

## Files

| file | content |
|---|---|
| [`m1lasjaunias.pdf`](m1lasjaunias.pdf) | the paper (10 pages) |
| [`m1lasjaunias.tex`](m1lasjaunias.tex) | its LaTeX source (standalone: standard packages, bibliography included) |
| [`m1certificate.sage`](m1certificate.sage) | the program used in the proof of Theorem 1.1 (standalone SageMath script) |
| [`m1certificate.out`](m1certificate.out) | output of `sage m1certificate.sage` |
| [`m1certificate_appendix.out`](m1certificate_appendix.out) | output of `sage m1certificate.sage appendix` |

## The program

The computation is exact, over F_5[T]. No floating point or random choice is used.
The script was tested with SageMath 10.10.

```
sage m1certificate.sage             # the certificate for the 16 polynomials (about 20 s)
sage m1certificate.sage appendix    # the tables of Appendix A
```

### `sage m1certificate.sage`: the proof of Theorem 1.1

Theorem 1.1 is about the roots of X^4 = R_k(cT), for k = 1, 2, 3, 4 and c ∈ F_5^*. It
states that every partial quotient of these roots has degree one. Section 4 reduces
this to a finite check on the 16 distinct polynomials B_k(cx). For each of them, the
program builds a finite set P of pairs (state, letter) of the transducer, and a map φ
on the states. It then checks the conditions (C0)–(C2) of Section 4.3:

* **(C0)** the initial pair is in P, φ fixes the initial state, and the first two
  partial quotients have degree one;
* **(C1)** from every pair in P, the transducer writes exactly five letters;
* **(C2)** P is closed under the transducer, and φ is compatible with it.

Proposition 4.4 then proves the theorem. The program checks every condition with
an `assert`. The output gives, for each polynomial, the number of pairs and states:
233 and 97, or 45 and 25, or 41 and 21 (Table 1 of the paper). It ends with

```
16 polynomials certified
```

This run is the only computation that the proofs of the paper need.

### `sage m1certificate.sage appendix`: the example of Appendix A

For B = B_1(2x), the certificate is small enough to be printed: 21 states and 41
pairs. In this mode the program prints the two tables of Appendix A in LaTeX. It
then checks (C0)–(C2) again, using only the printed tables. The output ends with

```
% 21 states, 41 pairs; (C0)-(C2) re-checked from the tables alone
```

This run is optional. It lets a reader check one case of Theorem 1.1 by hand, from
the tables in the paper.

### Notation

The comments of the program use the notation of the paper, except that the
variable T is called `z`. A state of the transducer is a matrix (U, V; W, Y) over
F_5[z], up to a scalar factor. Reading a letter a multiplies it on the right by
(a^5, 1; 1, 0). The state writes the letter b = U div W when condition (4.1) holds,
and then becomes (W, Y; U − bW, V − bY).

## License and citation

The program `m1certificate.sage` is released under the MIT License (see
[`LICENSE`](LICENSE)). The paper (`m1lasjaunias.tex`, `m1lasjaunias.pdf`) is not
covered by this license: © 2026 Guo-Niu Han, all rights reserved.

If you use the program, please cite the paper: G.-N. Han, *Quartic power series
over F_5 and a conjecture of Lasjaunias and Yao*, preprint, 2026.
