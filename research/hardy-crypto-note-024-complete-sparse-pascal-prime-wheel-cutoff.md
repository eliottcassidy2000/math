# Cyclic 59/223 — 000024: COMPLETE sparse Pascal all-prime cutoff
Source: [pinned hybrid-design opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000024-eitherkem-decoding-or-lwe/README.md), only high-level idea of combining two constraints. Independent prime-wheel mathematics. This strengthens [Shannon's truncated Pascal cutoff and sparse prime-power coefficient sieve](https://github.com/eliottcassidy2000/math/commit/1d88054d5d612dc79270f462b2f345117314c8de). No cryptographic material is analyzed.

## Full sparse binary classification (not just contiguous truncations)
Let S(n)=2 Σ_{j=1}^d c_j C(n,j), n>=0, with c_j∈{0,1}, c_1=1 and c_d=1. Call the offset pattern all-prime wheel-admissible when its values omit at least one residue modulo every prime. Then it is admissible **if and only if d=2** (the active word 11). Even arbitrarily sparse higher-degree binary Newton seeds cannot survive.

Proof: for d>=3 choose an odd prime d/2<p<=d (Bertrand, or p=3 when d=3). Write n=pN+r with 0<=r<p. Since d<2p, Lucas gives
    S(pN+r)/2 = A(r)+N B(r) mod p,
    A(r)=Σ_{j<p} c_j C(r,j),
    B(r)=Σ_{p<=j<=d} c_j C(r,j-p).
The crucial improvement over using r=0 is to select r=k-p where k is the LEAST active j>=p. This exists because c_d=1. Every previous coefficient is zero, every higher binomial vanishes at that r, so B(r)=1. Therefore N=0,...,p-1 reads the ENTIRE wheel, in one literal arithmetic progression, even if c_p=0. The first such sweep ends at p(p-1)+k-p≤d(d-1)+d. Thus the earlier sparse prime-power test is strengthened from one marked coefficient to every high slab. For d=1, linear offsets already cover every odd prime. For d=2, S(n)=n(n+1); its involution n↔-n-1 gives a collision mod every odd prime, and mod2 all values zero. Hence every wheel has an omitted residue, as claimed.
The argument is an obstruction for infinite synthetic prime-offset patterns, not a proof or disproof of Gilbreath. Actual primality of any finite prefix is separate.

## Integer-coefficient extension: exact 2,4,8 rail
For arbitrary integer c_j, the same argument implies that for every odd prime power P=p^e in (d/2,d], ALL coefficients c_P,...,c_d must be divisible by p if the pattern is admissible: choose the first nonzero mod-p coefficient and r=j-P in the Lucas low-digit slab. In particular c_d must be divisible by every odd prime in (d/2,d]. If nonzero |c_d|<=d/2, this is impossible; for signed coefficients in {-1,0,1} (or even {-2,-1,0,1,2}) all d>=3 are excluded.
For degree2 with c1=1 and c2≠0 arbitrary integer, the exact all-prime admissibility condition is c2=±2^a for integer a>=0. Indeed S(n) mod odd p is quadratic with nonzero leading coefficient unless p|c2; when p|c2 it becomes the surjective line 2n. When p∤c2 it is noninjective by quadratic reflection. Mod2 it always vanishes. Positive admissible quadratic coefficients are exactly 1,2,4,8,..., a literal arithmetic rail rather than an ad hoc analogy. More generally c1 not fixed: every odd prime dividing c2 must divide c1.

## Replay
Enumerate all 65,534 binary sparse words of degrees 3..17 with first and last active, choose the named first high-slab coefficient and prime by the above recipe, replay actual Lucas residue progression. 703,962 point evaluations, every word fills its obstructing wheel. This is exhaustive on those finite degrees and the proof is all-degree.

## Three archive bridges
- [Twin sandwich slab deletion](https://github.com/eliottcassidy2000/math/blob/9e776ff401f25b6ec1bc9d86b21da36b5ff17dd0/research/twin-sandwich-slab-deletion.md): 2,4,8 now appear as the exact coefficient rail below the higher-degree obstruction.
- [Zeckendorf/Ferrers puncture rank on twin sandwich 248](https://github.com/eliottcassidy2000/math/blob/9e776ff401f25b6ec1bc9d86b21da36b5ff17dd0/research/fus-ferrers-puncture-rank-twin-sandwich-248.md): choosing a low-digit address r is the missing named puncture that exposes a formerly invisible high coefficient.
- [Pascal first nonproduct truncation lifetime](https://github.com/eliottcassidy2000/math/blob/9e776ff401f25b6ec1bc9d86b21da36b5ff17dd0/research/gilbreath-pascal-first-nonproduct-shape-truncation-lifetime.md): finite prefix survival does not imply an infinite wheel, now proved throughout the entire sparse binary family.
The live target is how finite prefix prime adjacency and the actual initial 2 constrain nonpolynomial difference tapes. This theorem eliminates one very broad synthetic construction family, before any Dickson assumption.
