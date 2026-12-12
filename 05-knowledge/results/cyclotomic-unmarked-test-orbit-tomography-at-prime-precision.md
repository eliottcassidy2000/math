# Unmarked composite-orbit tomography at one precision

A marked test cycle, attached to a registered bank, lets us reconstruct the **entire original cycle-length multiset** without marking any original port, resolving tame sectors, varying precision, or multiplying hidden maps. The sole measurement is the total dimension modulo p of the first hidden ideal before and after each attachment.

This varies the test cycle rather than the precision in the [fixed-port hidden-volume inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/53600e318facf5659364e41b860230921d6620e1/tensor-gluing/unmarked-hidden-volume-inverse.md). It uses the [mixed-orbit block formula and tame split](https://github.com/eliottcassidy2000/math/blob/2f558a21b9534c69772b239ab3033d97995bf6be/05-knowledge/results/cyclotomic-hidden-transfer-spectral-digit-filtration.md). A bound on the original total size (or on its tame parts) tells us which test orders it suffices to try, but the count of fixed ports is recovered by the experiment, not by subtracting from that size.

## The scalar response to one test orbit

Write m_(a,m) for the number of original cycles of length p^a m, with m prime to p. For any tame test order d define
```
S_a(d) = Σ_m m_(a,m) gcd(d,m).
```
Attach one cycle of length p^t d, for t≥1. Subtract the original hidden dimension and the known test–test contribution d p^(t−1). Call the result H_d(t). Then
```
H_d(t) = Σ_(a≥0) S_a(d) p^min(a,t−1)
       + Σ_(a≥1) S_a(d) p^min(t,a−1).
```
In the unscaled sheet observer modulo p, a block into a positive level b from level a has dimension p^min(a,b−1); a block into level zero has dimension zero. Every original–test orbit pair shares exactly gcd(d,m) tame characters, with these dimensions in both directions. The test contributes d character-wise self-blocks of dimension p^(t−1). The old–old terms cancel, so the response is valid for a completely unmarked old bank. The use of tame characters here is in the proof, not an additional observable supplied to the reconstruction.

## First invert depth, then invert tame order

Put Y_t(d)=Σ_(a≥t) S_a(d) for t≥1. Taking a first difference gives
```
[H_d(t+1)−H_d(t)] / [(p−1)p^(t−1)] = Y_t(d)+pY_(t+2)(d).
```
The first sum changes at a≥t; the second changes at a≥t+2, with jump p times as large. The largest t with a nonzero difference for d=1 is the largest original occupied positive level A; equivalently stop when the difference first vanishes, since it is positive for every 1≤t≤A. Then solve the displayed system downward from Y_(A+1)=Y_(A+2)=0. First differences of these tails give S_a(d) for all positive a. Finally H_d(1) has coefficient one on S_0(d), so it determines the level-zero count as well. If there are no positive levels then H_d is constant and directly gives S_0(d).

The tame inverse uses gcd(d,m)=Σ_(e|d,e|m) φ(e). Thus
```
T_a(e) = (1/φ(e)) Σ_(d|e) μ(e/d) S_a(d) = Σ_(m: e|m) m_(a,m),
m_(a,m) = Σ_(r≥1) μ(r) T_a(mr).
```
Here μ is the Möbius function. Both sums are finite with a known bound on m; it suffices to test every tame d up to that bound, or just divisors of a known common multiple. The output is a cycle-length multiset, not an isomorphism of any unknown seam maps.

## Worked example

At p=2 take lengths 1,3,4,6, each once. At d=1, the responses H_d(t) for t=1,2,3,4 are 7,9,11,11. At d=3 they are 13,17,19,19. The depth inverse yields respectively S_(0,1,2)=(2,1,1) and (4,3,1). Dividing each coordinate's difference by φ(3)=2 gives the counts (1,1,0) at tame part three; subtracting gives (1,0,1) at tame part one. These are exactly the stated lengths.

**Scope.** The queries attach a known cyclic summand separately each time, and then read the unscaled sheet-kernel dimension on that enlarged register. This is not an inverse of the unperturbed scalar volumes without those controlled additions, nor a statement about Frobenius descent.
