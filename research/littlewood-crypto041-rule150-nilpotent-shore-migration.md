# 041: Rule150 complementary-ring transfer and odd/even nilpotent migration

Scope: [000041-pke-from-many-sbox-rounds](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000041-pke-from-many-sbox-rounds) is cryptographic engineering; manifest only inspected. Independent cellular automata and graph harmonic analysis extending [040](https://github.com/eliottcassidy2000/math/commit/76330d75d1dc2a4ab45122b93530f41f46639b99).

Take h=2^a, q=2^s (s>=2) and rings h(q−1),h(q+1). Rule150 is A=I+Rule90.

* The transient part has exactly two Jordan blocks of size h at eigenvalue0, and both belong to the SAME ring: q−1 shore if s even, q+1 shore if s odd.
* For every μ∈F_q^* excluding 1, the stable pair has two Jordan blocks of size h at μ.
* At μ=1, there are four blocks of size h/2 if h>=2 and two singleton blocks if h=1.

Thus the parity of field degree literally switches the entire nilpotent defect from one shore to the other. Both shores' constant sectors become stable, rather than dying as in Rule90.

## Proof
All Rule90 eigenvalues shift by 1 with no change in Jordan lengths. At generic nonzero λ, there are two size-h blocks across the stable pair, with λ=1 lying on trace(1)=s mod2 as shown in 039. That λ becomes μ=0. At λ=0 there were four half-height blocks or two singleton blocks from the two rings, now at μ=1. All other λ run through F_q^* except1 and give exactly μ∈F_q^* except1. These observations prove the classification, including which ring carries nilpotent modes.

## Fixed-count and transient law
For t>=1 write e=2^{v2(t)}, d=gcd(t,q−1). Dimension of fixed space at time t for the paired rings is
2(d−1) min(h,e) + 4 min(h/2,e)  (h>=2);
for h=1 it is 2d.
This follows since a Jordan block of size b at μ≠0 contributes min(b,e) when μ^t=1, zero otherwise. Rule90 fixed-space dimension was 2d min(h,e). Hence when h>=2, the Rule150 excess is precisely 2e if e<h, and zero if e>=h. At h=1 both rules have identical fixed-count sequences on paired rings. At h>=2 they have identical counts once time is divisible by h, but not earlier.

Uniform transient time distribution is P(T≤j)=2^{-2h+2min(h,j)}. The Sierpinski Rule90 transient previously cleared in ceil(h/2) steps by a double-width local zero; Rule150 takes exactly h steps because its zero is simple at the moved λ=1 root. Paired stable period remains h(q−1): the nonzero eigenvalues except1 include a primitive generator of F_q^*, and their size-h Jordan block supplies factor h (q>=4), despite the half-height blocks at μ=1.

Examples at q32 (s5 odd), h8: all 16 transient bits live on ring264, and full transient time8 rather than Rule90's4. At q16 (s4 even), h8 they all live on ring120. This turns the 15/17 and 31/33 echoes into an exact parity-controlled switch of memory.

## Dictionary
The two opposite Fermat/Mersenne rails, earlier 1/8-wedge common-sign CRT obstruction, and Rule90/150 Gilbreath boundary model share the distinction between an aggregate pair law and the named shore carrying the defect. The peer's 3-to-5 exterior torsion shores are an analogous transfer but a different operator. No cipher, nonlinear Rule30 or open conjecture claim.
