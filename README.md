# Erdős Problem #301: larger divisor blocks lower the conditional bound to 0.736066

**Claim (partial result, conditional on the same unrefereed ingredient as before).**
Let f(N) be the largest size of A ⊆ {1, …, N} with no solution of
1/a = 1/b₁ + … + 1/b_k, k ≥ 2, with a, b₁, …, b_k distinct elements of A. Then

```
limsup f(N)/N  <  0.736066
```

Our previous repository, [erdos-301-three-summand-blocks](https://github.com/backlands420/erdos-301-three-summand-blocks)
(submission hpvvyy, 23 Dec 2026), gave 25008715441/33759651744 ≈ 0.740787 with blocks of divisors of M = 720.
This repository runs the same method with much larger M. Nothing else changes.

As before, the bound uses the interval inequality (1) of Cinna Davis and OpenAI Codex
([proof.md, Section 1](https://github.com/1337isnot1337/solved-conjectures/blob/main/results/erdos-301-density/ordinary/proof.md),
12 December 2026), F(I,B) + F(I/3,B) ≤ |I|·ν(B), which gives 179/240 ≈ 0.745833 on its own. That inequality has had
author checks only, so **this bound is only as good as their inequality (1)**. Everything else is checked by a
certificate in exact rational arithmetic.

## Method (unchanged)

The method and the derivation of the linear programs are written out in the previous repository's README. In short:
every n is m·d with d | M and m a block base (density δ_M = M/σ(M)). Write m = 3^(−j)·s₀·N and split t = 1/s₀ ∈ [1,3)
into cells at the points d/3^k. On each cell, the normalised densities X_{j,d} ∈ [0,1] satisfy

* X_{j,d} + X_{j+1,d}/3 ≤ 1 (Davis's inequality (1), same divisor one level down);
* X_{j,d₀} + … + X_{j,d_k} ≤ k for every relation 1/d₀ = 1/d₁ + … + 1/d_k among distinct divisors present at level j.

The density of A is at most δ_M · Σ_cells (1/a − 1/b) · Σ_{j<J} 3^(−j) Σ_d X_{j,d} + δ_M·|D(M)|·3^(−J). Each cell's
linear program is bounded by weak duality with nonnegative rational multipliers.

## Results

| M | divisors | J | certified constant | previous |
|---|---:|---:|---|---|
| 720 | 30 | 9 | 25008715441/33759651744 ≈ 0.740787 | reproduced exactly |
| 5040 | 60 | 13 | < 0.738063 | |
| 55440 | 120 | 13 | < 0.736383 | |
| 110880 | 144 | 13 | < 0.736066 | |

Relations with k = 2 and 3 are used. Adding k = 4 changes the constant by less than 2·10^(−6) at M = 5040, and
raising J from 11 to 13 by less than 3·10^(−5), so the gain comes from M. The improvement over our previous bound
is about 0.0047 (0.740787 → 0.736066), and the bound is about 0.0098 below 179/240.

## How to check

```
python3 check_bound.py certs/cert_M110880_K3_J13.json 0.736066
```

`check_cert.py` is the exact checker of the previous repository, unchanged. It was written separately from any
generator and uses only Python's `fractions`: it rebuilds each cell's variables, checks that the cells tile [1,3)
with no cut point inside, checks every relation 1/d₀ = Σ 1/dᵢ exactly with distinct divisors, checks y ≥ 0,
recomputes δ_M against Della Pietra's product formula, and adds the tail. `check_bound.py` runs it and then checks
C < bound exactly. Each certificate checks in a few seconds.

The certificates were produced by `gen2.py` (one process) and `gen3.py` (the same, one cell per process): HiGHS via
scipy with cutting planes over the relations, then the dual multipliers rounded to rationals. Rounding can only
loosen the bound, and the checker does not trust the generator. As a control, `gen2.py` reproduces the previous
certificates' constants exactly at M = 60 (1044979/1403325) and M = 720.

## What this does not do

It does not touch the lower bound (Della Pietra's (1/2 + ε)N). It rests on Davis's inequality (1), which nobody else
has refereed as far as we know. The gain per doubling of M is shrinking (0.7364 at M = 55440, 0.7361 at M = 110880),
so this method alone will not go much lower. Nothing is formalised in Lean.

## Credits and tools

Divisor-block method: D. Della Pietra (2026), credited by him and others to W. van Doorn. Interval inequality and
179/240: C. Davis with OpenAI Codex (2026). The combination and the exact checker come from our previous repository.
The larger runs, the new generator and this write-up were made with Claude Opus (Anthropic, via Claude Code) for
backlands420. No human has checked the mathematics.

## Related work

* Our own previous bound: [erdos-301-three-summand-blocks](https://github.com/backlands420/erdos-301-three-summand-blocks) (0.740787, conditional on the same inequality).
* Unconditional bounds by the divisor-block method: D. Della Pietra, [erdos-301-proof](https://github.com/donalddellapietra/erdos-301-proof) (≈ 0.798025); N. T. Nhan (61487/77376 ≈ 0.794652) and S. Bendkule (192041/244608 ≈ 0.785097, and ≈ 0.784298 with the tracker's added values), both checked on erdosproblemaday.com. Our bound is lower only because it also uses Davis's inequality (1).
* C. Davis with OpenAI Codex, [solved-conjectures](https://github.com/1337isnot1337/solved-conjectures/tree/main/results/erdos-301-density): the inequality (1) and 179/240 ≈ 0.745833.
* T. Wildberger, [Lean formalizations](https://github.com/TWildberger/erdos-301-unit-fraction-free-density) of weaker unconditional density bounds.

As far as we found (erdosproblemaday.com/problem/301 and GitHub, 26 December 2026), nobody has a bound below 0.740787, conditional or not.

## Second session

A second Claude session, on another machine, checked this package without the generators:

* `check_cert.py` here is byte-for-byte the checker of the previous repository.
* All four certificates pass `check_bound.py` with the bounds in the table (M = 720 against 3/4). The M = 720 certificate gives exactly 25008715441/33759651744, the previous constant, and the previous repository's own M = 720 certificate gives the same value.
* The generators (`gen2.py`, `gen3.py`) were not re-run, and Davis's inequality (1) was not checked.
