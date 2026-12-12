# CRT cutoff robustness: discard overloaded marks and count lost witnesses

This is a restricted extension of [Erdős's crossing-palette cutoff](https://github.com/eliottcassidy2000/math/commit/948aaf1f06ed690147b5bf72aee50874c55a0495/); it is not a solution of Conjectures.io #25 and not a representation theorem for Pollock. The pointwise cap need not hold on all marks, nor does every row need a clean witness in every screen. It suffices to keep a large fraction of the witnesses clean. The exceptional count is charged only for rows actually missing too many clean witnesses, not for all integers matching an overloaded mark.

## Setup and finite statement

Use the k screens and legal delayed rows from the crossing-palette theorem. For each marked atom (p,a), its load d(p,a) is the number of screens accepting it. Choose any set of overloaded atoms B whose complement has load at most D; delete B from every palette to obtain clean palettes. Assume the original screen mass is <=L and its omission probability >=eta, or just assume these for the clean palettes. Deleted atoms only improve both hypotheses if the original ones hold.

Let A(X) count activated positive integers through X. Let A_good(X;s) count those with an activating row supplying clean witnesses to at least k-s distinct screens, even though it may supply no clean witness for any of the remaining s. Let E_B(X;s) count integers n<=X for which
```
sum_(p<=X: (p,n mod p) in B) d(p,n mod p) > s.
```
Then
```
A(X) <= A_good(X;s) + E_B(X;s).
```
For constants delta,c,C>0 depending only on D,L,eta and every 0<=s<=delta k,
```
A_good(X;s)/X <= C exp(-c k) uniformly in X.
```
In particular, without imposing any pointwise bound on original loads,
```
A(X)/X <= C exp(-c k)
          + (2/(s+1)) sum_(p<=X) (1/p) sum_(a: (p,a) in B) d(p,a).
```
If the rows are known structurally to have at least k-s clean witnesses, the second term vanishes even if every row uses some overloaded atom, and even if the overloaded atoms have arbitrarily large total mass. In applications estimated nonstructurally, the exact E_B bound is preferable to the first-moment relaxation. The distinction is akin to preserving the marked exception set in a tournament projection, rather than treating physical matches as independent.

## Proof

If n is activated, any witnessing row has modulus <=n<=X. If it has no clean witness in at least s+1 screens, each such screen requires an actual overloaded residue witnessed at a prime dividing that row modulus (hence <=X). Even allowing one witness to serve many screens, the count of those screens is at most the sum of their witnessed atoms' full screen loads. This proves the pointwise split, and averaging actual congruence counts <=X/p+1<=2X/p over primes <=X gives the displayed first-moment bound.

For clean-good rows retain Erdős's odd truncation R, with Haar bound rho^j for the clean Bonferroni product over any j marked screens, 0<rho<1. This is an application of the source's self-bounding and convex-excess comparison to the clean palettes, not a new assertion about the original crossing atoms. From at least k-s clean screens choose one witness per screen. Long witness primes >Y take up at most Db of them, whenever Y^(b+1)>X, since their product divides the active row modulus and each witnessed clean atom serves at most D screens. Therefore the same signed short-prime endpoint expansion gives
```
A_good(X;s)/X <= [binom(k,j)/binom(k-s-Db,j)] * [rho^j+Y^(2Rj)/X].
```
The denominator is valid whenever j<=k-s-Db. Set a=(1+rho)/2 and delta=(1-a)/2. Take j=floor(epsilon k), with epsilon>0 small enough to ensure (4DR+1)epsilon<=delta and epsilon<=1/(8D), and take Y=X^(1/(4Rj)), b=4Rj (when j>=1). If there is a clean-good row, it requires >=(k-s)/D distinct clean primes, so X>=2^((k-s)/D) and, by shrinking epsilon depending on R,D, Y>=2. Factorwise the binomial ratio in the denominator is at least [1-(s+Db+j)/k]^j>=a^j. The Haar term is then (rho/a)^j. The endpoint term is at most a^-j X^-1/2<=2^(epsilon k-(1-delta)k/(2D)), which decays exponentially by the epsilon bound and delta<1/2. When j=0 the trivial bound for the bounded range of k is absorbed by C. This proves the claimed uniform estimate.

## Structural example and a limit of the method

Assign each of k screens a private, distinct prime and one clean residue there, with all screens also accepting the same residue modulo an extra prime P. Every row uses P in that residue and uses its selected k-s private primes in their clean residues, for any k-s subset, where s is positive and <=delta k. Every such row requires the extra prime to cover missing screens. The original load at P is k. Deleting its shared mark invalidates every row as a k-screen clean row. The tolerant version nevertheless bounds *all* those rows exponentially. In contrast, if a bank lets the common mark alone cover all its screens, the bad-atom term cannot be eliminated: a row with that single modulus already has asymptotic density 1/P. Thus no conclusion from typical low load alone without accounting for how many witnesses are lost.

The tool for non-Erdős representation banks is a diagnostic, not an existence result: if a proposed delayed family of chart witnesses has enough low-load congruence requirements, it cannot cover positive density unless a substantial fraction of its successful rows escape those requirements. Global sparsity of marked bad atoms does not certify pointwise coverage.

This uses the continuing signed arc-swap [58028fa](https://github.com/eliottcassidy2000/math/commit/58028fa23f45ca4dd4f98784760129c63246e469), conserved defect [420295b](https://github.com/eliottcassidy2000/math/commit/420295b08067e03a46efcee31b95f852da3ac0df), and stable-core [c3f620d](https://github.com/eliottcassidy2000/math/commit/c3f620d8f6509f75a59bc0fbc8e28931017287fc) session draws in the arithmetic direction.
