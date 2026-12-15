# Friezes, the one-eighth wedge, factoring, and moment aliasing

The archived [one-eighth wedge](https://github.com/eliottcassidy2000/math/blob/e299cef524028c85e5414f1eac417e7d29a6855b/05-knowledge/results/micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md) keeps nonzero addresses up to two independent signs and transpose. The [odd-frieze dictionary](https://github.com/eliottcassidy2000/math/blob/c04cde2db2cacb2f7fdb1f173619cb8bce8e4a00/05-knowledge/results/moore57_fermat17_boundary_and_odd_friezes_20261208.md) uses the standard two-by-two continuant transfer. Here that transfer gives an exact address test, a distinct orientation obstruction, and a complexity boundary. The finite-moment connection is an alias test, not a new counterexample to MC(3).

## One transfer, different readouts

Let T(a)=[[a,−1],[1,0]], so det T(a)=1. Then
```
tr(T(a)T(b))+2 = ab,
T(a)T(0)T(b) = −T(a+b).
```
Multiplication uses a trace of a two-step return; addition uses the open three-step transfer with the central sign retained. They are two reads on explicitly marked words, not interchangeable operations on the trace alone. These equalities are valid over any commutative ring.

For odd N≥3 take the archived wedge 1≤a≤b≤(N−1)/2. The smallest row with a zero product modulo N is exactly the least prime divisor when N is composite (and no row is zero when N is prime). Indeed any earlier positive row index is a unit. If p is least, the pair (p,N/p) belongs to the wedge. A symmetric real-size fraction of cells does not become a reduction in Boolean input length: there are on the order of N² cells, exponential in the bit length of N.

## A new framed distinction: GL versus SL

At a zero cell C=T(a)T(b)+I=[[0,−a],[b,0]] is square-zero. It is GL₂(Z/N)-conjugate to J=[[0,1],[0,0]] exactly when gcd(a,b,N)=1. Necessity follows by reduction at any common prime divisor (then C becomes zero but J does not). Sufficiency uses the basis (Cv,v) for v=(1,1), of determinant −(a+b), a unit at every prime by the zero and gcd conditions. At each prime power exactly one of a,b is a unit and the other is zero. Consequently for a general vector v=(x,y) the basis determinant −b x²−a y², whenever a unit, differs from −(a+b) by a unit square locally, and hence globally by CRT. Conversely every such square is obtained by scaling (1,1). Thus the conjugacy may be taken in SL₂ **if and only if −(a+b) is a unit square modulo N**. This does not follow from the local determinant-one transfers or the zero trace test. For (a,b,N)=(3,5,15), GL conjugacy holds but SL does not (−8 is nonsquare mod 5); for (5,9,45) the oriented test passes since 11²≡−14 mod 45.

If the primitive condition gcd(a,b,N)=1 is also required in the wedge, the first row is the smallest **full prime-power block** p^e in the factorization when there are at least two distinct prime divisors. A pure prime power has no primitive cell in the wedge. To see this, a primitive zero product distributes each full prime-power block to exactly one leg; any nontrivial leg is at least the least block. Choose that block and its complement to attain equality. This is an exact unlabelled-vs-oriented local comparison for shtuka reconstruction: recording a determinant-one transition matrix does not certify a determinant-one **change of chart**. No global gluing or norm control follows.

### How much orientation survives signed folding?

For a fixed unordered nonempty partition A|B of the prime-power factors of odd N, choose an ordering once. The primitive cells with this support are in bijection with units via a+b: it determines each leg on its assigned CRT components, and the other leg there is zero. Their GL₂ conjugacy is one class, and the SL₂ classes are indexed by unit square classes. Indeed two cyclic bases differ by the centralizer of J, whose matrices [[u,v],[0,u]] have determinants u². Before folding there are 2^ω(N) equally numerous orientation classes.

Independent sign reflections multiply a+b by −1 on their own shore only. Let η(S)=1 if shore S contains a prime ≡3 mod 4, and 0 otherwise. The two toggles act on disjoint coordinates, so the exact number of orientation labels compatible with reconstruction *up to the forgotten signs* is 2^(ω(N)−η(A)−η(B)), still with equal frequencies over wedge addresses for that unordered partition. Transposition fixes the determinant label and merely exchanges the shores. For 65 all four labels survive; for 15 two survive; for 21 both local sign bits can be changed by the two reflections. The wedge still reconstructs the oriented table if the reflection choices are retained as marks. This is a loss only when the actual signs of the transitions have been quotiented out.

## The uniform Boolean complexity boundary

The threshold language “there is a zero cell in row ≤B” is in UP∩coUP with certificate the uniquely encoded sorted complete prime factorization, for *both* answers. Multiplying the certificate and applying the deterministic [Agrawal–Kayal–Saxena primality test](https://annals.math.princeton.edu/2004/160-2/p12) verifies it in polynomial bit time. Use a canonical format and impose ownership of every bit (no arbitrary padding). Binary search on B finds the least factor, and iteration factors N in polynomial time **with the decision oracle**; neither assertion puts the search in FP without that oracle. For the primitive threshold, the same certificate reads the smallest full prime-power block instead. The raw wedge, primitive wedge, and oriented wedge are different tests.

For any such inner decision oracle A in NP∩coNP, every adaptive polynomial-time A computation has yes and no certificates: guess its whole transcript, certify each oracle answer on its actual queried side, and replay deterministically. Thus P^A⊆NP∩coNP. At every nonzero level of the [ordinary uniform Boolean polynomial hierarchy](https://research.ibm.com/publications/the-polynomial-time-hierarchy), the final existential or universal block can absorb the respective witness verification, so adjoining this oracle does not change any Σ_k^P or Π_k^P. A polynomial-time many-one NP-hardness proof for the individual threshold would instead imply NP=coNP; no such hardness is asserted here.

The situation changes when arbitrary circuits of the two reads share marked bits. Over F₂ the addition and multiplication identities give XOR and AND, with NOT obtained by adding 1. They implement arbitrary Boolean circuits. A quantified system of these *wired* reads encodes the ordinary bounded-alternation QBF problems with no extra alternation: append internal gate values to the last block, using validity AND output for an existential final block, or validity IMPLIES output for a universal one. The wire trace is uniquely determined by every input assignment. This is an exact carrier for each level, not a level separation or a claim that one unwired frieze is a universal circuit.

## MC(3) is not a finite wedge moment test

The natural MC(3) reading here is the Mathieu conjecture for SU(3); it is distinct from the archive's Gaussian GMC(3) family. [Zwart, Theorem 2.2](https://arxiv.org/abs/2511.16561) records the dimension-preserving implication MC(SU(N))⇒JC(N); [Zhang's explicit consequence](https://zzhang-iu.github.io/papers/direct-consequences-jacobian/index.html) applies it in dimension three. I independently expanded the displayed Keller map's Jacobian to the single coefficient −2 and evaluated the three supplied rational points, all mapping to (−1/4,0,0). Their coordinates lie in Z[1/2], so the collision and unit Jacobian remain literal modulo *every odd prime*. This independently checks the algebraic input, not an explicit Haar counterexample or a new disproof. The transfer is by the stated representation-theoretic implication, not a reinterpretation of all Haar integrals as table entries.

The finite-modulus obstruction is already exact in its one-angle model. Under SU(3) Haar, write U₁₁=ρ z by choosing the phase of the left action diag(z,z⁻¹,1), with z uniform on the circle independent of ρ. The first column is uniform on the complex unit sphere, so ρ² has density 2(1−u) on [0,1]. If that circle alone is replaced by its M-point grid, keeping the other Haar variables exact, all positive pure powers vanish until order M; at order M the false contribution is
```
E[ρ^M] = 2 / ((M/2+1)(M/2+2)).
```
Exact recovery of the *modular* phase table from its signed wedge preserves this alias, not the Haar integral. Even changing the phase tag by multiplication a can shorten the first alias to M/gcd(a,M); a unit relabels the full bucket, whereas a nonunit collapses actual addresses.

For a signed control where cancellation also uses a second integration, use the archive's [Gaussian Archimedes family at ν=1](https://github.com/eliottcassidy2000/math/blob/57d67e95a184de2238725c2a5723f09770bb82b6/01-canon/theorems/THM-3290-archimedes-flatness-and-the-gmc3-gvc3-counterexample-family.md). On the sphere its azimuth polynomial is w⁻¹(1+w)(1−t²(1+w)²)², with w=z². Keep the t integral but replace z by any odd M-point grid (M≥3). Then w permutes the grid, and the exact first false pure moment is k=ceil(M/4). After t integration the Laurent polynomial for the kth moment is w⁻ᵏ times
```
sum_(j=0)^(2k) (−1)^j binom(2k,j) (1+w)^(k+2j)/(2j+1).
```
The true constant term vanishes by the archived identity. The support is [−k,4k], so at the first possible alias only exponent M contributes. At M=4k−1 its coefficient is 5k/(4k+1). At M=4k−3 and k≥2 it is binom(5k,3)/(4k+1)−2k(5k−2)/(4k−1), strictly positive (the sign numerator factors as (k−1)(100k+7)). This sharp false-positive horizon concerns a different functional from SU(3) Haar; its value is precisely in showing where the modular reconstruction ceases to transfer.

Exact checks: first wedge rows and 2,578 zero cells through odd N=255; SL determinant characterization directly on small moduli; 199 rational grid comparisons near the first Gaussian alias for odd M≤201. No result in this note proves PH noncollapse, global absolute-shtuka descent, or the recovery of a lost Haar coordinate by a modular table.
