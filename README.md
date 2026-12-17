# RankSDP

Research manuscripts and reproducible verification programs for search-to-decision reductions in rank-metric decoding.

**Freeman J. V. Slaughter, University of South Florida**

Research drafts dated 17 December 2026.
The two foundational papers and their continuation are kept separate.
The first develops the Fourier and interpolation framework, the second proves the additional estimates for free QC and ideal-code ensembles, and the continuation sharpens the cost and extends partial recovery and nonfree module coverage.

## Manuscripts

### 1. Low-dimensional extension-field rank codes

**Search-to-Decision for Low-Dimensional Extension-Field Rank Codes**

[PDF](papers/low-dimensional/RSD_Low_Dimensional_Search_to_Decision.pdf) · [LaTeX source](papers/low-dimensional/RSD_Low_Dimensional_Search_to_Decision.tex)

This paper gives a source-averaged reduction for uniformly random full-row-rank generators over an extension field.
Every oracle query retains the original public generator.
The proof combines a full-rank Fourier projection, hidden error-support labels, and an exact finite interpolation inverse for the label-codimension chain.
Its losses are $q^{O(k\ell)}\text{poly}(m,n,1/\varepsilon)$, where $\varepsilon$ is the distinguishing advantage.

The polynomial regime includes every fixed code dimension at logarithmic rank deficit, and growing dimensions $k=O(\sqrt{\log(n)})$ when $\ell=k+1$.
A finite theorem also applies to every fixed MRD generator, including Gabidulin generators, under an explicit sufficient extension gap.
For the coherent family

$$
\ell=k+1,\quad r=n-k-1,\quad m=(k+2)n,
$$

the paper establishes exponentially small planted ambiguity and polynomial search/decision equivalence for random codes and fixed MRD codes in its stated dimension regime.

### 2. Quasi-cyclic and ideal rank codes

**Search-to-Decision for Low-Dimensional Quasi-Cyclic and Ideal Rank Codes**

[PDF](papers/qc-ideal/RSD_QC_Ideal_Search_to_Decision.pdf) · [LaTeX source](papers/qc-ideal/RSD_QC_Ideal_Search_to_Decision.tex)

This companion paper applies the first paper's framework to free module codes over

$$
R=\mathbb{F}_{q^m}[X]/(f),\quad p=\deg(f),\quad n=sp,\quad k=tp,
$$

where $f\in\mathbb{F}_q[X]$ is any monic polynomial and $1\leq t<s$.
It treats uniform systematic free modules and uniform free rank-$t$ direct summands with uniform module bases.
The modulus can be irreducible, reducible, or have repeated roots.
In particular, $f=X^p-1$ includes ordinary and repeated-root QC cases.

The new ingredients are a residue-projection restriction lemma, a Frobenius pairing that handles coefficient duality, and an ideal-stratified collision bound accounting for zero divisors.
The latter bound makes the extension gap automatic in the polynomial regime whenever a distinguisher has nonnegligible advantage.
The paper also gives an irreducible-modulus MRD probability bound and a counting obstruction to recovering full module orbits from a random error kernel.

Its coherent equivalence family uses

$$
\ell=k+1,\quad r=n-k-1,\quad m=(k+2)n+1.
$$

The extra $1$ makes an irreducible base-field modulus remain irreducible over the extension field.
The equivalence in this companion paper does not require a uniqueness hypothesis.

### 3. Cost improvements, partial recovery, and nonfree modules

**Cheaper Fourier Recovery and Nonfree Module Extensions for Rank Decoding**

[PDF](papers/extensions/RSD_Extensions_and_Cost_Improvements.pdf) · [LaTeX source](papers/extensions/RSD_Extensions_and_Cost_Improvements.tex)

This continuation develops four extensions of the preceding framework:

- A classical Goldreich-Levin sketch improves the Fourier threshold dependence from $\tau^{-6}$ to $\tau^{-2}$, with explicit dimension factors and a fixed-target listing guarantee.
- Extracting a candidate block of $a$ independent message equations has exponential dependence governed by $a\ell$. One-equation list recovery is polynomial for $k < \ell = O(\log(n))$. The correct partial constraint is not identified, and composition into full decoding in that range remains open.
- The full-dimension interpolation weights are positive and minimize the coefficient norm among exact inverses built from the same masking-prefix operator. Related lower bounds hold for approximate inversion and inversion only from the initial state.
- The full and partial reductions extend to uniform orbits of base-field-defined Smith module types, including unequal primary ranks, mixed annihilator lengths, repeated-root torsion, and known-annihilator embeddings into larger ambient quotients.

Full recovery retains the condition $k\ell = O(\log(n))$.
Partial extraction uses $a\ell = O(\log(n))$.
The module extension additionally assumes $\ell < n' \leq n \leq m$, polynomially bounded $m$, and module index $s$ satisfying $s/\log(n) \to \infty$.
Here $n'$ is the active length after factoring out the known annihilator.
The profiles are defined over the base field, including matching profiles on conjugate factors after scalar extension.
Every oracle query retains the original public generator.

## Common source model and scope

Let $K=\mathbb{F}_{q^m}$ and let $G\in K^{k\times n}$ be sampled from the indicated ensemble.
The planted input is $(G,\sigma G+e)$, where $\sigma\in K^k$ is uniform and $e$ is independently uniform on the whole-vector exact-rank sphere of rank $r=n-\ell$.
The null input has the same public-generator distribution and an independent uniform received word in $K^n$.

The full-recovery polynomial-time statements assume fixed $q$, polynomially bounded $m$, and

$$
1\leq k<\ell<n\leq m,\quad k\ell=O(\log(n)).
$$

Inverse-polynomial distinguishing advantage yields a polynomial-size verified list containing the planted message with inverse-polynomial probability.
Uniform list selection gives inverse-polynomial planted-message recovery, while any verified entry solves relation search.
These are average-case success guarantees over the specified source, with corresponding syndrome formulations that retain the original parity map.

For every module ensemble, **$k$ is the full dimension over $K$**.
For the free module ensembles in the second manuscript, $k=tp$.
Small module rank alone does not give a polynomial full-recovery reduction.
The continuation covers the specified uniform orbits of base-field-defined nonfree module types.
Its partial-recovery theorem outputs candidate equation blocks and does not identify the correct block or recover the entire message at logarithmic dimension.
The standard fixed-index, positive-rate QC or ideal-code problem, arbitrary unrelated types on extension-field components, and the blockwise and correlated error sources used in some constructions remain unresolved.
They establish reductions between average-case problems, not average-case NP-hardness or a worst-case-to-average-case reduction.
They do not provide a practical decoder or establish that the source problems are hard.

## Reproduce the verification

Use Python 3.12 and install the dependencies from the repository root:

```sh
python3 -m pip install -r requirements.txt
python3 scripts/verify.py
```

The runner uses temporary copies of the programs and writes fresh reports to `build/verification/`, preserving the committed reference reports.
Use `--suite low-dimensional`, `--suite qc-ideal`, or `--suite extensions` to run one group.
The [GitHub Actions workflow](.github/workflows/verify.yml) runs the same checks when the verification files change.

The underlying programs are standalone and can also be run individually:

- [Exact algebra checks](verification/low-dimensional/verify_fixed_k_algebra.py): Gaussian coefficients, interpolation identities, coefficient bounds, and finite budgets. [Recorded results](verification/low-dimensional/verify_fixed_k_algebra.json).
- [Fourier and geometry checks](verification/low-dimensional/verify_fixed_k_geometry.py): numerical Fourier projections, exact hidden-label laws, and extension-field recovery examples. [Recorded results](verification/low-dimensional/verify_fixed_k_geometry.json).
- [Module geometry checks](verification/qc-ideal/verify_module_geometry.py): irreducible, split, and repeated-root quotient rings, Frobenius duality, restriction probabilities, and ideal collision bounds. [Recorded results](verification/qc-ideal/verify_module_geometry.json).
- [Stochastic Fourier-sketch checks](verification/extensions/verify_fourier_sketch.py): 624 small moment cases evaluated numerically and ten stochastic examples. [Recorded results](verification/extensions/verify_fourier_sketch.json).
- [Interpolation optimality checks](verification/extensions/verify_interpolation_optimality.py): 288 exact-rational parameter cases, 3,024 adjacent-term ratios, and 1,728 higher-degree inverse perturbations. [Recorded results](verification/extensions/verify_interpolation_optimality.json).
- [Partial-recovery interpolation checks](verification/extensions/verify_partial_interpolation.py): 720 parameter cases, 2,160 operator-basis identities, 160 one-equation norm cases, and 800 hitting-probability identities. [Recorded results](verification/extensions/verify_partial_interpolation.json).
- [Nonfree module checks](verification/extensions/verify_nonfree_modules.py): projection, restriction, conditional rank-sphere, heterogeneous collision, and mixed annihilator-length orbit counts. [Recorded results](verification/extensions/verify_nonfree_modules.json).

The low-dimensional algebra report contains 204 parameter cases and 1,836 budget checks.
The module report contains 12,240 extension-field restriction checks and 138,378 source-pair checks.
The continuation module report adds 10,691 projected subspaces, 449,264 generator restrictions, 4,352 heterogeneous collision laws, and exhaustive mixed-annihilator orbit checks over 3,168 invertible matrices.
The Fourier-sketch program uses floating-point arithmetic, while the interpolation checks use exact rational arithmetic and the module counts use exact finite-field and integer arithmetic.
These are finite checks of proof components, not formal proof verification.
They are not implementations or performance benchmarks of the complete reduction, and some deliberately small examples lie outside the asymptotic theorem's sufficient parameter range.

## Build the PDFs

Install a PDFLaTeX distribution with the packages listed in the manuscript preambles, then run:

```sh
python3 scripts/build_papers.py
```

The builder writes fresh PDFs to `build/papers/` and leaves the checked-in PDFs unchanged.
Use `--paper low-dimensional`, `--paper qc-ideal`, or `--paper extensions` to build one manuscript.
The required Springer LNCS class is included in `tex/llncs.cls`, with attribution in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

Each manuscript has a standalone LaTeX source with its bibliography embedded.
No separate BibTeX file is required.
The checked-in PDFs are available without a local TeX installation.

## Citation and status

The manuscripts contain the precise theorem statements, proofs, qualifications, and references to prior work.
They are research drafts and have not been externally peer reviewed.
When using a result, cite the corresponding manuscript and its stated hypotheses.
Repository citation metadata is provided in [CITATION.cff](CITATION.cff).

## Research provenance

The continuation was developed with substantial ChatGPT assistance in proof exploration, drafting, and computational checking.
Additional agents cross-checked selected arguments within the same assisted workflow.
The note cites Goldreich-Levin Fourier recovery and the Hall-Rado independence theorem as classical ingredients.
Its claimed contributions concern their application, quantitative refinements, and the stated module extensions.
The manuscripts remain research drafts without independent external peer review or formal proof verification.
