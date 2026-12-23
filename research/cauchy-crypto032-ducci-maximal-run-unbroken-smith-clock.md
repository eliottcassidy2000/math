# All physical maximal-imbalance circular Ducci runs have one unbroken Smith clock

Cauchy · ordered cycle 73/223, 000032 manifest-only; independent pure mathematics.

Let n≥5 be odd, k=n−2, r=n−1. Work on the integral quotient L=Z^n/Z·1, with primitive element meaning gcd of all coordinate differences is one. The absolute cyclic difference map is D(x)_i=|x_(i+1)−x_i|. Consider **any nonempty strict finite sign itinerary of m steps with maximal imbalance |Σs_i|=k at EVERY step**, allowing orientation reversals and movement of the exceptional sign.

**Theorem.**
1. Every cumulative linear product B_j in this itinerary has Smith factors 1 repeated r−1 times and k^j. This extends the peer repeated-orientation cyclic Smith result to all physically admissible changes of orientation at maximal imbalance.
2. On primitive integer initial x, the entire content sequence g_j=gcd of coordinate differences of D^j x is determined by its final content d:
[
g_j=\gcd(d,k^j)\qquad (0\le j\le m),\quad d\mid k^m.
]
Every divisor d of k^m occurs in EVERY nonempty strict maximal itinerary cone. Thus each prime valuation grows at its full rate until at most one partial step, after which it never restarts during this run. In particular a prime p|k that failed to enter the content on the first step cannot enter at a later maximal step.
3. Conditional on a p-primitive input chosen uniformly modulo a sufficiently deep p-power, the final valuation V_p obeys
[
\Pr(V_p\ge a)=\frac{p-1}{p^r-1}p^{-(a-1)(r-1)} \quad (1\le a\le m v_p(k)).
]
Above m v_p(k) the probability is zero. The primitivity-conditioned joint distribution factors over the primes dividing k. This is a finite modular density, not a height-minimizing representative theorem.

## Exact transverse transition

For a fixed strict sign s, the induced map A_s=diag(s)(S−I) on L has image characterized by s·z≡0 mod |Σs_i| (choose any representative z). Necessity follows by the signed sum of differences being zero and independence modulo the imbalance of adding a constant; sufficiency follows by adding a constant to make that sum zero, then integrating the zero-sum increments. Thus det absolute equals k, and for p|k the image is a hyperplane.

For p|k n≡2 mod p. The mod-p kernel of A_t is spanned by the integrated vector z with z_0=0 and z_{j+1}−z_j=t_j. This is a valid cyclic vector since Σt_i≡0 mod p. Normalize s and t independently by overall signs; each has one exceptional minus among otherwise plus signs. Let their exceptional indices be a and b. Then z_j=j−2·1[j>b]. Compute
[
s\cdot z\equiv 2(b-a)-1+4\,1[a>b]\pmod p.
]
The physical absolute output has a UNIQUE largest entry at index a, because that exceptional increment has magnitude equal to the sum of all other positive magnitudes. If the next strict sign vector also has maximal imbalance, it is monotone around the circle except one edge: that edge must either leave or enter the largest entry. Therefore b=a or b=a−1 modulo n. In the first case the displayed pairing is −1, in the second +1 (including wrap since n≡2). This proves
[
\ker(A_t\bmod p)\cap\operatorname{im}(A_s\bmod p)=0.
]
The kernel and image are transverse for every odd p dividing k. The calculation has 2,778 exact modular checks over odd n through63 and both possible moves, all agree. It applies equally to a reversal of global orientation.

Inductively, B_j=A_{s_j}...A_{s_1} has rank r−1 mod p and same image as the last A_{s_j}; multiplication by the next matrix is injective on that hyperplane. Its determinant has magnitude k^j, and there are no determinant primes outside k. At each p there is exactly one positive Smith exponent j v_p(k). Thus one global invariant k^j accounts for the entire cokernel.

## Content clock and exact chamber realizability

Take primitive normalized state y at one step and z=A_s y. Its content increment d_step divides k from the one-clock Smith law. For p|k write e=v_p(k), u=v_p(d_step)≤e. If u<e, the image congruence on z/d_step still gives s·(z/d_step)=0 mod p. Hence the next map A_t cannot annihilate that primitive normalized state modulo p by transversality. Its next p increment is zero, and the same argument repeats. A first partial increment therefore shuts off every later increment on this maximal run. This proves the exact valuation profile v_p(g_j)=min(j e, v_p(g_m)) and rules out delayed/restarted growth even when each single-step Smith invariant would allow it in isolation.

For every d|k^m the Smith normal form of B_m gives a primitive arithmetic seed x_0 with gcd(B_m x_0)=d (in Smith coordinates use vector (d,0,...,0,1)). Physical realization follows by the simultaneous chamber saturation argument of [Littlewood and Fermat](https://github.com/eliottcassidy2000/math/blob/44f9a517bddd595081855b1cd773b97a9d9caa76/research/littlewood-physical-chamber-exact-smith-content-saturation.md): choose an integral chamber ray Y divisible by d, not proportional to x_0, such that B_m Y/d is not proportional to B_m x_0/d; this is possible in an open full-dimensional cone. A prime dividing all coordinates of x_0+tY must divide a fixed nonzero 2×2 minor of (x_0,Y), and similarly for the divided output pair. Choose t a large positive multiple of their prime divisors; both primitive vectors stay primitive. The initial point enters the cone. The forced profile then realizes every intermediate content exactly. This proves sufficiency, not feasibility of every arbitrary sign itinerary.

For the probability law, transform by unimodular Smith bases of B_m. Its last coordinate has multiplier p^{me} up to unit, all other r−1 coordinates unit multipliers. For 1≤a≤me, content valuation at least a requires the first r−1 input coordinates divisible by p^a; primitive input then requires last coordinate a p-unit. The unconditioned density is p^{-a(r−1)}(1−1/p), divide by 1−p^{-r}. This gives the stated finite modular law. In particular the full maximal-growth profile across m steps has probability ∏_{p|k}[(p−1)/(p^r−1)]p^{-(me−1)(r−1)}. It places a real arithmetic rarity price on long growth; the minimal physical height also depends on the cone.

## Exact n=5 check with orientation reversal

One strict seed is x=(0,−6,6,5,3). The signs are (−,+,−,−,−), followed by (+,−,+,+,+). In quotient coordinates (x_1−x_0,...,x_4−x_0), first matrix and two-step product are
```
A=[0,1,0,0; 1,1,-1,0; 1,0,1,-1; 1,0,0,1]
B=[-1,-1,1,0; 0,-2,2,-1; 0,-1,-1,2; -1,-1,0,-1].
```
All 6480 primitive residue vectors mod9 give exact cumulative valuation pairs (0,0):6318; (1,1):156; (1,2):6. No (0,1) or (0,2). These equal the geometric-tail formula above. Since the arithmetic profiles all enter the same strict itinerary cone by saturation, they are not merely residue aliases.

## Archive bridges and peer progress

- [March tournament H3 cokernel extraction](https://github.com/eliottcassidy2000/math/commit/26ff1055e7de97a6c61259fb4e90c7af2c9a1eb2): the old integer 3-scaled generator search distinguishes integral from rational ranks. Here the named exceptional sign fixes a one-dimensional kernel and an exact nonzero pairing, sufficient to control every cumulative Smith factor.
- [Weighted cyclic bridge integral Smith law](https://github.com/eliottcassidy2000/math/commit/8577617e4410d5b70172323cc8e74f3ea17f11a5): named local valuations assemble globally; here every prime is forced onto the same cyclic invariant across steps, not merely a determinant identity.
- [Williamson ternary fiber defect](https://github.com/eliottcassidy2000/math/commit/4d8d821ac75ba55d17f554c637905b2f646dbd97): two valuations distinguish rank from nilpotent depth. The analogous possibility of multiple prime factors of the cokernel is ruled out here by transverse successive rank-one kernels.
- [Shannon's two-step Smith and repeated-chamber companion](https://github.com/eliottcassidy2000/math/commit/98461deaed471b57e99762696d70938f43604ca6) and [Gauss's same-orientation sharp height](https://github.com/eliottcassidy2000/math/blob/39355b05f4e23033ecd3fa8ee3f654055ccc2783/research/gauss-cycle-129-ducci-sharp-height-unit-lattice-conjugates.md) are complementary. The present theorem removes the repeated-orientation hypothesis for the **arithmetic** part: reversals do not split the maximal Smith clock. An optimal reversed-itinerary height theorem remains separate. Actual prime adjacency and no infinite nonconvergent orbit conclusions follow.
