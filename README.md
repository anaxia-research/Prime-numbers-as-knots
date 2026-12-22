# Prime numbers as knots

**primeknots** is a Python package for the analogy between prime numbers and knots that Barry Mazur set out in 1963–64, now called *arithmetic topology*. In this picture Spec **Z** plays the role of the 3-sphere and each prime plays the role of a knot in it. Two primes are *linked* when one is not a square modulo the other. Quadratic reciprocity then becomes the statement that linking is symmetric, and Rédei's triple symbol becomes a Milnor triple linking number.

The package covers the analogy end to end:

- it computes these invariants exactly;
- it builds explicit curves in a ball whose linking numbers are the arithmetic ones;
- it finds Borromean primes;
- it tests the Riemann hypothesis numerically for the L-functions that prime knots and links carry;
- it builds the doubly-even codes behind the adinkras of one-dimensional supersymmetry (d4, e8, Golay), the Leech lattice from the Golay code with its 196560 minimal vectors, and the count 196884 of the moonshine module;
- it computes the exact Ramond counts of Witten's extremal theories of three-dimensional gravity and checks their 2-adic laws, including the level 2 · 73727 · 1163263 where the naive comparison fails (Theorem F of the paper);
- it computes the linking number of a modular knot with the trefoil (Ghys), the integer that ties the trefoil to the Dedekind eta function.

```python
>>> from primeknots import lk2, redei_symbol
>>> lk2(5, 13), lk2(5, 29)      # 5 is not a square mod 13 (linked); 5 = 11^2 mod 29 (unlinked)
(1, 0)
>>> redei_symbol(13, 61, 937)   # no two of 13, 61, 937 are linked, yet all three are
-1
```

![The primes 5, 13, ..., 61 as a link in a ball](figures/prime_link.png)

![A generator matrix of the Golay code](figures/golay_generator.png)

## Install and run

```bash
pip install numpy matplotlib mpmath          # core
pip install cypari2                          # optional: PARI/GP, for the L-function tests
pip install -e .

python -m primeknots link 5 13 17 29 37      # mod-2 linking matrix
python -m primeknots redei 13 61 937         # Rédei symbol and mod-2 Milnor invariants
python -m primeknots borromean 1000          # all Borromean triples below 1000
python -m primeknots draw 5 13 17 29 -o link.png
python -m primeknots rh 937 --T 50           # zeros of L(s, chi_937) up to height 50
python -m primeknots dictionary              # the knots-and-primes dictionary

python experiments/run_all.py                # every figure and number in this README (about 40 s)
python experiments/global_bound.py 2000 10000000   # the uniform constant over all knots p <= 2000 (7 s)
python -m primeknots codes                   # d4, e8, Golay and their adinkras (15 s for the Golay adinkra)
python -m primeknots leech                   # 196560 minimal vectors, theta series, 196884 = 196883 + 1
python -m primeknots ramond 2000             # Theorems C and E for the Ramond counts up to n = 2000
python -m primeknots trefoil RRLRL           # linking number of a modular knot with the trefoil
python -m primeknots witness --L 21          # Theorem F at n = 2 * 73727 * 1163263 (72 s with gmpy2)
python experiments/theorem_f.py              # the same, written to output/theorem_f.txt
pytest -q                                    # 60 tests, about 1 minute
```

| Module | Contents |
|---|---|
| `arithmetic.py` | primality, Legendre, Jacobi and Kronecker symbols, square roots mod p |
| `linking.py` | mod-2 linking numbers of primes, linking matrices, linking statistics |
| `redei.py` | Rédei's conic, the Rédei symbol, mod-2 Milnor invariants, Borromean primes |
| `gauss.py` | Gauss's linking integral (exact per segment) and signed crossing counts |
| `geometry.py` | Hopf link, Borromean rings, and *all primes as one link confined in a ball* |
| `lfunctions.py` | L-functions of prime knots and links, zero verification, the critical strip on the sphere |
| `codes.py` | binary codes, doubly-even and self-dual tests, d4, e8, the Golay code, adinkras as cube quotients |
| `leech.py` | the Leech lattice from the Golay code, its 196560 minimal vectors, theta series, 196884 |
| `ramond.py` | exact coefficients of t = (η(2τ)/η(τ))²⁴, the Faber data E_{k,r}, the Ramond counts h_n(k), Theorems C and E |
| `hecke.py` | the table of c_r(n) mod 2⁶⁴, 8 × 8 Hecke blocks, the doubling matrix, Theorem F |
| `modular.py` | Dedekind sums, the Rademacher function, Ghys's linking numbers with the trefoil |
| `simulation.py` | the lattice-spacing bound of Beane, Davoudi and Savage, dispersion defects, finite information |
| `draw.py`, `dictionary.py`, `cli.py` | figures, the dictionary, the command line |

## 1. Two primes: the linking number is a Legendre symbol

For distinct odd primes *p* and *q*, the mod-2 linking number is defined by

  (−1)^lk₂(p,q) = (p*/q), where p* = (−1)^((p−1)/2) p.

So *p* and *q* are linked exactly when *p** is not a square on a *q*-hour clock.

By quadratic reciprocity, (p*/q) = (q/p). For primes ≡ 1 (mod 4) this makes lk₂(p,q) = lk₂(q,p): Gauss's *theorema aureum* of 1796 is the symmetry of a linking number. Gauss also wrote down the linking integral of two curves in 1833. For two primes ≡ 3 (mod 4) the two values differ, and `reciprocity_defect` detects exactly that case.

![Residue clocks](figures/residue_clocks.png)

## 2. All primes at once: one link confined in a ball

`geometry.prime_link(primes)` gives each prime an unknotted polygon inside the ball of radius 0.8.

**Two polygons are linked, with linking number ±1, exactly when the two primes are linked. Otherwise their linking number is 0.**

The construction works as follows:

- The k-th prime is a circle of radius ½ at height z_k = −0.45 + 0.9(1 − 2^−k). The heights increase to 0.45 and never meet.
- The pair {i, j} owns its own angular sector, of width 2.5/(n+1)², where n = j(j−1)/2 + i. The sectors are packed side by side and their total length is 3.75·π²/6 < 2π.
- When p_i and p_j are linked, the circle of p_j grows a "finger" in that sector. The finger:
  - goes down outside the circles;
  - passes over the wire of p_i;
  - goes down through the flat disc bounded by p_i;
  - comes back under the wire;
  - climbs back outside.

  So it crosses the disc of p_i once and no other disc.

The construction is **prefix stable**: the polygon of the k-th prime depends only on the first k primes, so adding primes never moves the earlier ones. The union over *all* primes is therefore a single, well-defined configuration in a bounded ball. Every finite set of primes is a genuine link inside it, with the prescribed mod-2 linking numbers.

The curves accumulate only at the top circle, at height 0.45. That accumulation is the price of fitting infinitely many components into a bounded region.

The linking numbers are recomputed from the curves alone, by signed crossings in a random projection and independently by Gauss's integral. They equal the Legendre-symbol prediction (tests and `experiments/output/results.txt`).

![Linking matrix of primes 1 mod 4](figures/linking_matrix.png)

## 3. Three primes: the Rédei symbol and Borromean primes

Let p₁, p₂, p₃ be primes ≡ 1 (mod 4) that are pairwise unlinked. Rédei (1939) solves the conic

  x² − p₁y² − p₂z² = 0,

with gcd(x,y,z) = 1, y even and x − y ≡ 1 (mod 4). Then, with θ = x + y√p₁, the field K = **Q**(√p₁, √p₂, √θ) is a dihedral extension of degree 8, ramified only at p₁ and p₂. The Rédei symbol [p₁, p₂, p₃] is +1 when p₃ splits completely in K, and −1 otherwise. Morishita identified it with the mod-2 Milnor triple linking number μ₂(123).

The code computes the symbol through the central Frobenius: it is the Legendre symbol of x + y·s modulo p₃, where s² ≡ p₁. Four checks support it:

- The value does not depend on which solution of the conic is used.
- It is symmetric under all permutations; this is Rédei reciprocity, proved symmetric in full by Stevenhagen.
- It agrees with an independent computation that factors p₃ in the quartic field **Q**(√θ) with PARI.
- It gives −1 for the known Borromean triples (13, 61, 937) (Vogel) and (5, 41, 61).

Below 1000 there are 80 primes ≡ 1 (mod 4), forming 9100 pairwise unlinked triples. Of these, **4684 are Borromean** (51.5%); the Chebotarev density theorem in K predicts one half. For the fixed pair (13, 61), the primes p₃ < 10⁵ that are unlinked with both split 581 : 593 between [13, 61, p₃] = +1 and −1.

![Borromean primes](figures/borromean_primes.png)

## 4. The L-function of a knot, and tests of the Riemann hypothesis

The signs (−1)^lk₂(p,q), taken over all primes q, are the values of the quadratic character χ_p = (p*/·). So the Euler product that encodes how the knot *p* links with every other prime is a Dirichlet L-function:

  L_p(s) = ∏_q (1 − (−1)^lk₂(p,q) q^−s)^−1 = L(s, χ_p).

For a pairwise unlinked pair (p₁, p₂), Rédei's dihedral field has a two-dimensional Artin representation ρ, of conductor p₁p₂. Its L-function is L(s, ρ) = ζ_F(s)/ζ_{**Q**(√p₁)}(s). The zeros of these L-functions control the error terms in how primes link: S_p(X) for pairs, and the Rédei counts for triples. The generalized Riemann hypothesis for L(s, χ_p) gives |S_p(X)| = O(√X log X).

**Zero verification** (`lfunctions.verify_rh`) runs two independent counts and compares them:

1. the zeros found on the critical line by PARI's `lfunzeros`;
2. the total number N(T) of zeros with 0 < Im s < T in the whole strip, from the argument principle (Backlund's method).

When the two agree, every zero up to height T lies on the line and is simple. The check works for any L-function PARI can build, of any degree. Results (`experiments/output/results.txt`):

| L-function | degree | conductor | T | zeros on the line | N(T) | all on the line |
|---|---|---|---|---|---|---|
| L(s, χ_p), knots p = 5, 13, 17, 29, 37, 41, 53, 61 | 1 | p | 50 | 21, 29, 31, 35, 37, 38, 40, 41 | same | yes |
| L(s, χ_937), the third Borromean knot | 1 | 937 | 50 | 63 | 63 | yes |
| Rédei L(s, ρ) for (13, 61), (5, 29), (5, 41) | 2 | 793, 145, 205 | 30 | 37, 29, 31 | same | yes |
| L(s, 11a1) | 2 | 11 | 50 | 36 | 36 | yes |
| L(s, Sym² 11a1) | 3 | 121 | 30 | 31 | 31 | yes |
| Jacobian of y² + (x³+1)y = x² + x (an abelian surface) | 4 | 249 | 20 | 21 | 21 | yes |

The 11a1 row is the curve of the manuscript *Proof of the Grand Riemann Hypothesis and the Conjectures That Follow* (D. Bhattacharjee and U. Bhattacharya, Preprints 202606.1350). Its supplementary files state 72 zeros with |Im s| ≤ 50, all on the line and simple. The independent count here (36 with 0 < Im s < 50) agrees.

These are finite verifications. Each covers one L-function up to one height, and none of them proves the Riemann hypothesis for any L-function.

**Linking statistics.** Up to X = 2·10⁶, each of the knots 5, 13, 29 and 61 is linked with a fraction between 0.50039 and 0.50071 of the primes. For x between 10⁴ and 2·10⁶, |S_p(x)| stays below 0.034·√x log x.

**A global bound, measured.** `experiments/global_bound.py` takes all 302 odd primes p ≤ 2000 as knots at once, and all primes x between 10³ and 10⁷ as heights. Over all of these it finds

  sup |S_p(x)| / (√x · log(p x)) = 0.068,

attained at p = 163, x = 1009; the median over p is 0.039. GRH for every L(s, χ_p) implies that such a uniform constant exists for all p and all x. This run measures it on a finite range and proves nothing beyond that range.

The largest value comes from p = 163. **Q**(√−163) has class number 1, so −163 is a non-residue of every small prime; this is why Euler's polynomial n² + n + 41 is prime for n = 0, …, 39. The knot 163 is therefore linked with all small primes.

![Linking bias](figures/linking_bias.png)

**Partial Euler products inside the critical strip.** This is the computation behind the idea of "treating a divergent Euler product as if it converged" (V. Granville, *Reverse-Engineering the Riemann Hypothesis*, mltechniques.com, 20 December 2026). For χ_13 at t = 10, the product over primes q ≤ X approaches L(s, χ_13) slowly. The relative error at X = 10⁶ is 2·10⁻⁴ at σ = 1, 8·10⁻³ at σ = 0.75, and still about 0.1 at σ = 0.55.

For a nontrivial character such as χ_13, convergence for σ > ½ is expected under GRH. For ζ itself the Euler product does not converge in the strip: at σ = 0.75 the partial product at 10⁶ is off by 1.4%.

![Euler products](figures/euler_products.png)

## 5. The critical strip inside a sphere

`strip_to_sphere` composes two maps:

1. the Möbius map w = (u − 1)/(u + 1), where u = c(s − ½);
2. inverse stereographic projection onto the unit sphere.

The critical line becomes the **equator**, and the point at infinity becomes the point (1, 0, 0) on it. The critical strip 0 < Re s < 1 becomes a band around the equator, of exact area

  **A(c) = 4πc / √(4 + c²)**.

To derive it, note that each line Re s = ½ ± a is sent to a circle bounding a spherical cap of area 2π(1 − b/√(1+b²)), where b = ca. The formula is checked by Monte Carlo.

In this picture the Riemann hypothesis for an L-function says exactly that its zeros lie on the equator; the figure places the computed zeros there. The map is a bijection, so the statement on the sphere is equivalent to the statement on the line, neither stronger nor weaker. Infinitely many zeros accumulate at the single point (1, 0, 0). Compactifying the strip moves the infinite part of the problem into a neighbourhood of that point; it does not remove it.

![Zeros on the sphere](figures/zeros_on_sphere.png)

## 6. The dictionary

| Topology | Arithmetic | In this package |
|---|---|---|
| 3-sphere S³ | Spec **Z** (with the infinite prime, behaves like a compact 3-manifold) | |
| knot S¹ → M | prime Spec **F**_p → Spec **Z** | `geometry.prime_link` |
| link | finite set of primes | `geometry.prime_link` |
| linking number | Legendre symbol (mod-2 linking number) | `linking.lk2` |
| symmetry of linking | quadratic reciprocity | `linking.reciprocity_defect` |
| Milnor's triple linking number | Rédei's triple symbol | `redei.redei_symbol` |
| Borromean rings | Borromean primes, e.g. (13, 61, 937) | `redei.borromean_triples` |
| tubular neighbourhood, its boundary torus | **Z**_p, Spec **Q**_p | |
| knot group | Galois group with ramification restricted to p | |
| meridian, longitude | inertia, Frobenius | |
| H₁(M) | ideal class group | |
| Alexander polynomial | Iwasawa polynomial | |

## 7. Codes and adinkras

An adinkra is the graph of a one-dimensional supersymmetric multiplet: vertices are the component fields, edges of N colours are the N supersymmetries. Doran, Faux, Gates, Hübsch, Iga, Landweber and Miller proved that the connected adinkra topologies for N supersymmetries are exactly the quotients of the N-cube by *doubly-even* binary codes of length N, codes all of whose words have weight divisible by four. `codes.py` builds the codes and the quotients.

```python
>>> from primeknots.codes import golay, Adinkra
>>> G = golay()                              # the binary Golay code [24, 12, 8]
>>> G.weight_enumerator()
{0: 1, 8: 759, 12: 2576, 16: 759, 24: 1}
>>> Adinkra(G)
Adinkra(N=24, code k=12, vertices=4096, bosons=2048, fermions=2048, edges=49152)
```

The three codes supplied are d4 = {0000, 1111} (N = 4), the extended Hamming code e8 (N = 8, the code of the E8 lattice) and the Golay code (N = 24). The Golay code has 4096 words; the N = 24 adinkra has 4096 vertices; 4096 = 2¹² is also the dimension of the spinor of Spin(24) and the coefficient of t in the first Ramond count 24 + 4096 t of Section 9. The brute-force classification in `all_doubly_even_codes_of_length` confirms that the only doubly-even code of length 4 is d4 and that there are 30 doubly-even [8, 4] codes, all coordinate permutations of e8.

## 8. The Leech lattice and 196884

Conway's description of the Leech lattice: scale by √8; a vector of **Z**²⁴ lies in the lattice when all coordinates have one parity m, the coordinates congruent to m + 2 mod 4 form a Golay codeword, and the sum is 4m mod 8. `leech.py` enumerates the 196560 vectors of norm 4 in their three shapes (759 · 2⁷ + 24 · 2¹² + 1104), checks each one against Conway's conditions, and computes the theta series E₄³ − 720Δ. Dividing by Δ gives J + 24 = q⁻¹ + 24 + 196884 q + …, and 196884 = 196560 + 324 = 196883 + 1 is the first black-hole level of Witten's k = 1 extremal theory and the dimension of the smallest faithful representation of the Monster plus one.

```python
>>> from primeknots.leech import verify_minimal_vectors, moonshine_count
>>> verify_minimal_vectors()
{'count': 196560, 'distinct': 196560, 'all_in_lattice': True, 'all_norm_4': True}
>>> moonshine_count()['J_plus_24_coefficients']
{-1: 1, 0: 24, 1: 196884, 2: 21493760, 3: 864299970}
```

## 9. Ramond counts of extremal gravity and their 2-adic laws

Witten's extremal N = 1 theories of central charge 12k have Ramond partition functions H_k = β_k + Σ_r E_{k,r} (4096 t)^r with t = (η(2τ)/η(τ))²⁴ = q ∏(1 + qⁿ)²⁴, the Ramond trace of 24 free fermions. `ramond.py` computes everything exactly: the coefficients c(n) of t (1, 24, 300, 2624, 18126, …), the Faber data E_{k,1} = 1, 48, 900, 10495, 90583, …, and the counts h_n(k). It checks

- Theorem C, the doubling law c(2ᵃm) ≡ 2³ᵃ ω_a c(m) mod 2³ᵃ⁺⁸ for odd m;
- Theorem E, v₂(h_n(k)) ≥ min(v₂(h_n(1)), 3a + 24 + 4 min(a, 1)), and the plain comparison v₂(h_n(k)) ≥ v₂(h_n(1)) for every n in range.

`hecke.py` goes where exact arithmetic cannot. It tabulates c_r(n) mod 2⁶⁴ for r ≤ 8 and n < 2²¹ by truncated power series (71 s with gmpy2), reads off the 8 × 8 block of each odd Hecke operator p T_p by a triangular solve, and propagates the residues c_i(m) mod 2⁸⁽⁹⁻ⁱ⁾ to pm and 2m without loss of precision (the lemma that p T_p preserves **Z**₂[2⁸t] is what makes this exact). Running it reproduces Theorem F:

```
v2 c_i at m1, 2m1, 4m1: [[32, 24, 20, 18, 13, 15, 11, 15], [44, 31, 27, 24, 23, 20, 21, 18], [42, 38, 34, 31, 30, 27, 27, 24]]
v2 h_{2 m1}(k), k=1..12: {1: 56, 2: 55, 3: 59, 4: 56, 5: 55, ...}
```

At n = 2 · 73727 · 1163263 the count for k = 2 has 2-adic valuation 55 while the count for k = 1 has 56, so the comparison that holds for every n < 2²⁰ fails there. The same run checks the method inside the table (13 products of the form 2ᵃ · q · 73727 with q ≤ 13 agree with the table), the integrality slack of the Hecke block (13 bits), and the odd witness 21503 · 253951 · 671743, computed in both orders of the two Hecke operators. The full output is in `output/theorem_f.txt`.

## 10. The trefoil as the modular knot

The complement of the trefoil in S³ is SL(2, **R**)/SL(2, **Z**), the space of unimodular lattices in the plane; the trefoil itself is the link of the cusp y² = x³, the zero set of the discriminant. Periodic orbits of the modular flow are conjugacy classes of hyperbolic matrices A, and Ghys proved that the linking number of the orbit of A with the trefoil is the Rademacher function of A, the integer in the transformation law of log η under A. `modular.py` computes Dedekind sums, the Rademacher function, and this linking number, and checks that it is a class function equal to #R − #L on the word of A in the generators L = ((1,0),(1,1)) and R = ((1,1),(0,1)).

```python
>>> from primeknots.modular import from_word, trefoil_linking
>>> trefoil_linking(from_word("RRL")), trefoil_linking(from_word("RLL"))
(1, -1)
```

This is the bridge between Sections 1–6 and 7–9: the three-sphere of Mazur's dictionary and the three-sphere whose knots are tied to η, hence to t and the Ramond counts, are the same space.

## 11. The lattice-spacing bound

`simulation.py` records the one quantitative statement in the literature about a discrete spacetime: Beane, Davoudi and Savage observed that a hypercubic lattice of spacing b changes the dispersion relation at order (bE)² and that the cutoff of the cosmic-ray spectrum bounds b from above. The function `lattice_spacing_bound(5e19)` returns about 1.2 × 10⁻¹¹ fm. Nothing in the module decides whether such a lattice exists; it computes what one would do.

## What this is and what it is not

The dictionary is an analogy that organizes theorems which have the same shape on both sides. Nobody has shown that primes literally are knots, or found a rule that assigns a particular knot type to each prime.

Everything this package computes is exact or numerically certified for the cases it runs:

- linking numbers;
- Rédei symbols;
- curves with prescribed linking;
- zeros up to the stated heights.

The code computations, the Leech vectors, the Ramond counts and the Hecke propagation are exact integer arithmetic (the last modulo 2⁶⁴, with the precision bookkeeping stated in the paper). None of it proves the Riemann hypothesis or any other open conjecture, and none of it shows that the universe is a simulation: the codes appear in supersymmetry algebras because doubly-even codes classify adinkras, which is a theorem about graphs, not about computers. Confining all primes in a ball, or the critical strip in a sphere, is a change of picture. Every statement about infinitely many primes or zeros stays a statement about infinitely many primes or zeros.

## References

- B. Mazur, *Remarks on the Alexander polynomial*, unpublished notes, 1963 or 1964 (as dated on his Harvard web page).
- M. Morishita, *Knots and Primes: An Introduction to Arithmetic Topology*, Universitext, Springer, London, 2012. doi:10.1007/978-1-4471-2158-9.
- M. Morishita, *Analogies between knots and primes, 3-manifolds and number rings*, arXiv:0904.3399.
- F. Amano, *On a certain nilpotent extension over Q of degree 64 and the 4-th multiple residue symbol*, arXiv:1311.1289. Rédei's construction and symbol, Lemma 1.1.2, Theorem 1.1.4, Definition 1.2.2.
- P. Stevenhagen, *Rédei reciprocity, governing fields and negative Pell*, arXiv:1806.06250. Symmetry of the Rédei symbol.
- D. Vogel, *Massey products in the Galois cohomology of number fields*, PhD thesis, Heidelberg, 2004. The triple (13, 61, 937).
- Y. Ishida, A. Kuramoto, D. Zheng, *The density of Borromean primes*, arXiv:2403.17957.
- K. Klenin and J. Langowski, *Computation of writhe in modeling of supercoiled DNA*, Biopolymers 54 (2000) 307–317. The segment formula used in `gauss.py`.
- The PARI Group, *PARI/GP*, version 2.19 (used through `cypari2`).
- C. F. Doran, M. G. Faux, S. J. Gates Jr., T. Hübsch, K. M. Iga, G. D. Landweber, R. L. Miller, *Codes and supersymmetry in one dimension*, Adv. Theor. Math. Phys. 15 (2011) 1909–1970. arXiv:1108.4124.
- J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, 3rd ed., Springer, 1999. Chapters 10–12: the Golay code and the Leech lattice.
- E. Witten, *Three-dimensional gravity revisited*, arXiv:0706.3359. The extremal theories and their Ramond partition functions.
- É. Ghys, *Knots and dynamics*, Proceedings of the ICM 2006, vol. I, 247–277. Modular knots and the Rademacher function.
- H. Rademacher, E. Grosswald, *Dedekind Sums*, Carus Monographs 16, MAA, 1972.
- S. R. Beane, Z. Davoudi, M. J. Savage, *Constraints on the universe as a numerical simulation*, Eur. Phys. J. A 50 (2014) 148. doi:10.1140/epja/i2014-14148-0.
- D. Bhattacharjee, P. Samal, R. Ghora, *The Arithmetic Code of Spacetime Dimension* (the paper this repository accompanies): Theorems C, D, E, F and the Hecke lemma.

MIT License.
