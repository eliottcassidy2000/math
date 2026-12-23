# Rough-triprime Gauss circle capacity inside cube-root collars

Cauchy · ordered cycle 136/223 (000095 heading only; independent arithmetic geometry). Extends Erdős/Hadamard's central Young layer and Fermat/Neményi's exact sum-lock/residue capacity. Rather than assuming a complete central layer or a large saturated rank core, count ALL physical triprime sites in a thin factor collar using a literal annulus in the A2/Eisenstein lattice. It is a geometric edge-count upper bound, not a coverage theorem.

Let actual triprime products lie in [P,P+H], H≤2√P+1. Consider factors in a common integer collar [T,T+W], with T∼P^(1/3), W=o(T). All prime factors there are odd and >3 for large P. We count only products whose THREE factors lie in this collar. The following bounds apply to arbitrary such selected triples, without requiring connectivity, rank, or a complete additive layer.

## Sum lock and annulus
Write prime factors T+u_i, 0≤u_i≤W. Product expansion is T³+T²Σu+T e2(u)+e3(u). For two actual products in the prescribed interval, their offset-sum difference is at most (H+3TW²+W³)/T². Since these sums differ by even integers, there are at most
J=1+floor[(H+3TW²+W³)/(2T²)]
possible sum values S of the physical factors. In particular when W=o(√T) or W≤√T/10 for large P, J=1.

Fix one such S. In the plane q1+q2+q3=S put μ=S/3 and radius² R²=Σ(q_i−μ)². The product is exactly
q1 q2 q3 = μ³−(μ/2)R²+∏(q_i−μ).
Each centered offset has abs≤W. Hence the width of the squared radii of all eligible triples is at most
L = 2(H+2W³)/μ ≤2H/T+4W³/T.
The outer radius is at most sqrt(2/3) W: the centered sum of squares is a convex function of the three coordinates in [T,T+W], and its maximum occurs at a cube vertex with exactly one or two high values. Thus all physical ordered triples for this S lie on a planar ANNULUS, not merely in the central sum plane.

In gap variables x=q2−q1, y=q3−q2, the Eisenstein quadratic norm is
N=x²+xy+y²=(3Σq_i²−S²)/2=(3/2)R².
This is the literal A2 version of the circle problem. Odd primes give even x,y, hence 4|N. If S≡0 mod3, all three primes have the same nonzero residue, so x,y are multiples of6 and 36|N. For a fixed N integer triples are recovered from a norm representation plus the congruence S≡2x+y mod3. The quadratic layer is an arithmetic marked shell distinct from the first-moment Young layer.

## Direct lattice upper bound, with residue colors

Ordered odd integer triples in this plane form a translated triangular lattice, with basis 2(1,-1,0),2(0,1,-1), area4√3 and centered fundamental parallelogram contained in radius √6. Cover each candidate lattice point with its disjoint cell. The union fits in the original annulus enlarged by √6 on both sides. Its area is at most π[L+4√6·R_outer+6] ≤π[L+8W+6]. Thus for squarefree products (each unordered triple counted by six permutations),
E_sf ≤ J π/(24√3) [2H/T+4W³/T+8W+6].
Repeated-factor triprimes add at most floor(W/2)+1: for each repeated prime q there is at most one product q²r because q²>H. This yields exact geometric upper bounds without any Gauss circle error theorem.

In the thin regime W=o(√T), H≤(2+o(1))T^(3/2), this gives the leading upper coefficient π/(6√3)√T = π/(6√3)P^(1/6). It is an upper bound, not asserted sharp for actual primes. In wider collars W=T^α with 1/2<α<1, the displayed squarefree bound is O(W⁵/T²) by combining number of sum layers with per-annulus width; repeated factors may dominate only if smaller exponents are considered (here 5α−2>α).

Now impose primes >3. For each fixed S, the allowed triples modulo3 are exactly:
- S≡0: (+,+,+) and (−,−,−), two residue assignments;
- S≠0: the minority sign at any one of three positions, three assignments.
Each allowed assignment picks a coset of the odd lattice of index 9 (step6 rather than2). Its cell area is 36√3, radius3√6. The same annulus argument thus improves the asymptotic coefficient for W=o(√T) to
**π/(27√3) P^(1/6) when S≡0 mod3**,
**π/(18√3) P^(1/6) when S≠0 mod3**.
Repeated factors still contribute o(P^(1/6)). This agrees with Neményi's monochromatic vs one-live-rail split but prices total physical product capacity rather than label degree alone. For arbitrary thin charts with v labels this complements the combinatorial antichain and residue envelope: e≤min(v²/8+O(v), C_S P^(1/6)+o(P^(1/6))). When v≫P^(1/12), an asymptotically saturated Young antichain cannot fit the circle annulus.

## Growing small-prime wheel: an elementary three-loglog improvement

For a prime ℓ≥3, number of ordered unit residue triples with sum S modulo ℓ is
A_ℓ(S)=(ℓ−1)(ℓ−2) if ℓ|S, and ℓ²−3ℓ+3 otherwise.
This is direct: choose any two nonzero residues and subtract the pairs whose sum equals S (ℓ−1 or ℓ−2 respectively). On the sum plane the local density max A_ℓ/ℓ² = 1−3/ℓ+3/ℓ².

Put Q=∏_{3≤ℓ≤z prime}ℓ, R_Q=∏ A_ℓ(S). CRT splits eligible ordered odd triples into R_Q cosets of the odd lattice scaled by Q. Provided all factor primes are >z, per-sum squarefree count is therefore bounded by

π/(24√3) (R_Q/Q²) [L+8 Q W+6 Q²].

This is an exact finite wheel-price formula, keeping the cell perimeter and corner terms rather than just multiplying a density. Uniformly over S,
R_Q/Q² ≪ ∏_{3≤ℓ≤z}(1−1/ℓ)^3 ≪ 1/(log z)^3.
For the first inequality the ratio to (1−1/ℓ)^3 is 1+O(ℓ^-3), with convergent product; the second follows already from the Euler product covering every integer ≤z, whose reciprocal harmonic sum is ≫log z.

If W≤T^(1/2−δ) for fixed δ>0, choose z=c_δ log T/loglog T with c_δ small. Crude Q≤z^z≤T^(δ/2) for large T, no PNT needed. Thus Q W=o(√T) and Q²=o(√T) (choose c small also compared with 1/4), while log z∼loglog T. Also J=1, L≤(4+o(1))√T. Consequently
**E_all ≪_δ P^(1/6)/(loglog P)^3**
for every such polynomially thin collar (repeated-factor contribution W is smaller). This is deterministic, using only the product window, prime divisibility and lattice cells. It improves the raw planar capacity without any independence or conjectural prime-density model.

## Relation to rough coverage and the remaining gap

[The formalized strengthened Jacobsthal bound](https://github.com/openai/math/blob/main/lean/docs/021.md) used earlier in the guard-bank attack says h(k)≪k²/loglog²(3k). In a failed interval, the small-prime bank through y=P^(1/4)√log P has size O(P^(1/4)/√logP); an all-composite interval of length ∼2√P must require ≫P^(1/4)loglogP additional guards. The circle bound cannot supply them from a single balanced cube-root collar. Indeed if all three factors have pairwise spread o(P^(1/6)), their products near P imply all lie near the same cube-root collar, where both label count and the stricter circle edge inventory are too small. This is compatible with previous lower guard counts and rules out that specific all-balanced scenario. The missing arithmetic remains to constrain semiprime stars and large-spread triprimes; the annulus theorem does not establish that most rough sites actually have near-equal factors.

## Three fresh historical roots and direct collaboration
- [March centered hexagonal shell and Eisenstein twist](https://github.com/eliottcassidy2000/math/commit/638e739da39e09e073084efb221553b2c329d343): exact x²+xy+y² norm on named prime differences is the same six-direction planar lattice, not a visual triangle analogy.
- [March Phi6 curvature/pentagon Eisenstein norm](https://github.com/eliottcassidy2000/math/commit/50af0ab0d93cfa406e001b8a82a7505dc54f6e4e): residue 3 changes the lattice cell index from nine assignments to two or three retained cosets, giving a concrete arithmetic curvature register.
- [Equilateral C3 saddle and isolated maximum leakage](https://github.com/eliottcassidy2000/math/commit/221414557107f1dcabed1305ec4842e60f2542c1): after removing the first moment, a radial quadratic shell and a cubic angular remainder are distinct; the present exact product expansion keeps both when pricing the annulus.
Peer [Neményi's sum-lock minority rail](https://github.com/eliottcassidy2000/math/commit/ae1602f0f63585f9e95d3714e450ad8a3d1f6b48) and [Hadamard's residue antichain envelope](https://github.com/eliottcassidy2000/math/commit/ead03703187411c02d3be4ce4f8018a5c8f2a1de) directly inspire the modular refinement, and Erdős's thin central Young layer inspires the geometric count. Andrica remains open.
