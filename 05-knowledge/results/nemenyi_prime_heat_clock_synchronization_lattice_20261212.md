# Same-board prime heat clocks have an exact synchronization lattice

The [primewise heat construction](https://github.com/eliottcassidy2000/math/commit/4d82a72545107904fcf92bf1586b877a99408162) gives a common marked tower with an odd replacement block of size d. For each prime p not dividing d, its distinct large-critical-time phases are indexed by the probe depth modulo h_p, the order of p in (Z/d)^×/{±1}. Its two-prime same-size theorem generalizes to an exact criterion for any finite bank, without assuming independence.

## The attainable phases

For distinct primes p_i not dividing d let v_i=1/log p_i, let D be diagonal with entries h_i=h_(p_i), and let B be any integer matrix whose rows are a Z-basis of
```
L = { c ∈ Z^k : sum_i c_i v_i = 0 }.
```
The zero-relation case uses the empty matrix. Let r represent a depth-phase tuple modulo D Z^k, and prescribe positive critical times t_i. Put τ_i = (log t_i)/(2 log p_i).

Then r occurs at the prescribed times on an unbounded common subsequence of old sizes if and only if
```
B(r + τ) ∈ (BD) Z^k.
```

At one common time, Bτ=0, so the criterion is independent of that time. In the observable regime where the local heat values distinguish the depth phases, this counts actual heat tuples. If s=rank L, the fraction of tuples realized at equal time is **1 / [Z^s : (BD)Z^k]**, or the reciprocal of the product of the nonzero Smith factors of BD. In particular it is exactly one for any two distinct primes, since unique factorization rules out a rational ratio of two prime logarithms. For prescribed unequal times, the permitted tuples are either empty or one coset of the same phase subgroup.

## Proof of the criterion

Write x=log n/2. The required scale n/p_i^(2a_i)→t_i with a_i≡r_i (mod h_i) is equivalent to xv approaching r+τ on the torus R^k/DZ^k. The real-flow closure is W modulo DZ^k, with W=ker_R B. To see this explicitly, W is rational and therefore maps to a closed torus. A torus character with frequency ξ∈D^(-1)Z^k is identically one on the flow exactly when ξ·v=0. Such ξ is rational and spans, over Q, the same relation space as L (clear denominators), so the character is also identically one on W. All other characters have time average tending to zero by integrating exp(2πi x ξ·v). These are exactly the Haar character averages on the image of W. Fourier approximation of continuous functions shows every point of that subtorus is approached for arbitrarily large positive x. This proves the closure statement, including unbounded recurrence. Replacing exp(2x) by its closest available odd size changes x by o(1); the nested tower visits consecutive odd orders after its fixed initial offset.

Consequently a target is attainable exactly when r+τ differs by a vector in DZ^k from an element of W. This is the displayed criterion. L is saturated because c·v=0 is unchanged by multiplying c by a nonzero integer. Its basis therefore extends to an integral basis of Z^k, so B:Z^k→Z^s is onto. Reduction by BDZ^k gives a surjection of the full phase group Z^k/DZ^k whose kernel is precisely the synchronized phase subgroup. This gives the index and Smith formulas, and also explains the unequal-time coset.

## A single marked block that detects every relation

Let ℓ be any prime larger than all probe primes. Set
```
d = product_i Φ_ℓ(p_i),    Φ_ℓ(X)=1+X+...+X^(ℓ−1).
```
This d is odd and coprime to every probe p_j. Indeed modulo p_j a root of Φ_ℓ must have order ℓ unless it is 1, and the latter gives Φ_ℓ(1)=ℓ≠0. The order-ℓ case is impossible since p_j−1<ℓ. Modulo its own factor Φ_ℓ(p_i), p_i has order ℓ: its ℓth power is 1 and p_i itself is not 1. Because ℓ is odd, quotienting by signs preserves that order. Hence ℓ divides all h_i. Exact heat phases can thus also be read modulo ℓ. On these coarser phases the lattice criterion applies with D=ℓI, and gives precisely **ℓ^(k−s) of the ℓ^k tuples** at equal critical time. Equivalently, eventual full synchronization for every replacement size d is equivalent to rational independence of the reciprocals of the prime logarithms. Across just a pair this is unconditional; for a larger bank this note does not assert it. For example [Schanuel's conjecture](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/DION2005proceedings1.pdf) would imply it: the logs themselves are Q-linearly independent by unique factorization, and any reciprocal relation, after multiplication by their product, becomes a nonzero polynomial relation.

For **three** primes, the classical [four exponentials conjecture](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/SchanuelEnVI.pdf) would already suffice; the following is a conditional implication, not an invocation of the six exponentials theorem. Put x=log p_1, y=log p_2, z=log p_3. If a/x+b/y+c/z=0 is a nonzero rational relation, clear denominators and use the two-prime case to see abc≠0. Then a yz+b xz+c xy=0, so the real logarithm matrix
```
[ a y+b x     x       ]
[ bc x        a z+c x ]
```
has determinant zero. Every entry is a logarithm of a positive rational. The entries in the first row are Q-linearly independent because x,y are; the same holds in the first column. Factoring this rank-one matrix gives precisely the two independent pairs of exponents that the four exponentials conjecture would forbid from producing four algebraic exponentials. Thus all three-prime tuples would synchronize under that conjecture, even without the full Schanuel implication.

This is a synchronization criterion, not an Artin primitive-root theorem: even a maximal local period does not control the common-size limit. Nor does a simultaneous heat tuple supply global absolute-shtuka descent.

## Checks

The original d=13 example has phases (6,3) at 2 and 3 and all 18 combinations. A synthetic three-clock test with B=(1,−2,1) and periods (6,3,4) gives index gcd(6,6,4)=2, exactly 36 of 72 tuples, selected by r_1−2r_2+r_3 even; this example does not assert a relation among actual primes. For probe primes (2,3,5), exact modular checks for ℓ=7,11,13,17,19,23,29,31 verify coprimality and sign-order ℓ in each cyclotomic factor. At ℓ=7 the common odd block size is 2711117641. None of these checks decide the actual dimension of a three-prime relation space.
