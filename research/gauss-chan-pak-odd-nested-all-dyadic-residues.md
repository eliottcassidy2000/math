# A 2-adic clock for full Chan–Pak counts with one middle vertex

Unlike even self-converse tournaments, odd self-converse tournaments can cover every odd class modulo every 2-power. Two fixed nested families suffice, and each asymptotically traverses its quarter of the modulus in a single exact cycle. This is a result about the **full** Hamilton-path count, not the mirror-fixed count. It does not give exact realization of an arbitrary target.

Start with either a singleton (F_0(k)=k) or a transitive triple (F_0(k)=k³). Repeatedly add a,b with a→old→b→a, where the two arrows involving the old tournament mean uniform directions to and from every old vertex. Every wrapped tournament is strongly connected; it is self-converse by swapping the new a,b at each step and fixing the old middle vertex. The [ordered-cover recurrence](https://github.com/eliottcassidy2000/math/blob/7b8a025fe7c5808b920bb162c51cad29035705d4/research/gauss-chan-pak-mirror-binary-spectrum-full-count-recurrence.md) is

    F_n = B^n F_0,
    B F(k) = k²F(k) + k(F(k+1)−F(k−1)).
    H_n = F_n(1).

The first wrapper gives H_1=3 on the singleton and H_1=9 on the triple. From then on those two counts stay respectively 3 and 1 modulo 4. For every s≥3 and all n beyond a finite cutoff depending on s, the residues H_n over a window of length 2^(s−2) are exactly all members of their class modulo 4, with no repeats and in an exactly periodic order modulo 2^s. More precisely, for h≥1 with 2+v₂(h)<s,

    v₂(H_(n+h)−H_n) = 2+v₂(h).

## Proof

Work modulo 2^s in the finite additive group of functions on Z/2^s represented by odd polynomials with integral coefficients. B preserves this group. Let I be the stable image of B; B acts bijectively on I, and both starting trajectories enter I. For instance s·2^s iterations suffice, since every strict descent in the image chain lowers its order by at least a factor of two.

Write Δ=B−1. Every odd polynomial F satisfies F(k)≡kF(1) mod 8 for odd k, by k²≡1 mod 8, and is even-valued at even k. For G an odd polynomial, BG is divisible by 4 at even k: the diagonal term contains k² and the two odd evaluations in the difference have the same parity. Thus all F∈I are divisible by 4 at even k. For F=BG∈I with G∈I, further

    F(k) ≡ 2k G(1) (mod 8) at even k,
    ΔF(k) ≡ 4 G(1) (mod 8) at odd k.

The first formula follows by using the odd-evaluation congruence and dropping the diagonal term. For the second, k²−1 vanishes mod 8 and the two even evaluations differ by 4G(1); odd multiplication leaves that residue unchanged. Also G(1) and F(1) have the same parity. Both starting polynomials give an odd H_n, since B preserves the parity of F(1).

At even k, ΔF=BΔG is divisible by 16: the diagonal factor is divisible by 4 times ΔG(k), itself divisible by 4; and its odd neighbor values are constant mod 8. It follows from the formula for Δ that Δ²F is divisible by 16 at odd k, and at first also at even k. Applying B to Δ²G lifts the latter bound to 32. Therefore Δ² maps I into S_4, where S_a is the subgroup of I of functions divisible by 2^a at odd arguments and 2^(a+1) at even ones.

In general Δ takes S_a into S_(a+1). Indeed B preserves S_a, hence is bijective on S_a, so F in S_a has a B-preimage G there. The formula for ΔF gives the improved bound at odd k (the diagonal coefficient there is divisible by 8). For the even improvement use ΔF=BΔG: its off-diagonal part uses the already improved odd bound, multiplied by even k, and its diagonal part uses the original even bound. This proves Δ^j F(1) is divisible by 2^(j+2) for j≥2.

Now expand B^h=(1+Δ)^h. The j=1 term in H_(n+h)−H_n has valuation exactly v₂(h)+2, since ΔF_n(1) is 4 mod 8. All j≥2 terms vanish modulo 2^(v₂(h)+3) by v₂(binom(h,j))≥v₂(h)−v₂(j) and j−v₂(j)≥1. This proves the stated distance law and gives a period of 2^(s−2) modulo 2^s. Distinct points within that period cannot coincide. The mod-4 base classes follow from H_(n+1)=H_n+F_n(2) and F_n(2)≡0 mod 4 for n≥1. The mirror-fixed count in either family is one: with a middle vertex every final representative must be a_i. An incoming step into the final pair from a larger label would require b_i, and any earlier reversal back to increasing would create a forbidden interior minimum. So the order increases throughout and all signs are forced.

In particular no 2-power sieve on the *full* path count alone can exclude any odd target, even when restricted to strongly connected self-converse tournaments with this one-middle-vertex structure. The separation is exact: the middle vertex is sufficient for all dyadic residues, while its folded count stays constant.

## Linear stabilization bound and residue decoder

In fact n≥ceil(s/2) suffices, uniformly even for the full vector of evaluations. Enlarge the polynomial functions to L=(Z/2^s)^(2^s). Finite Fitting decomposition gives L=J⊕N, with B invertible on J and nilpotent on N. The mod-2 action of B on all functions is the projector onto odd coordinates, so every vector in N is even at odd coordinates. The even coordinates of B N are then divisible by 4: k² contributes a factor 4 and the odd neighbor difference is even. A vector in N whose even coordinates are divisible by 4 is zero mod 4 on the odd coordinates as well. Indeed its orbit modulo 4 stays fixed there (k²=1 mod 4 at odd k, and the even neighbors vanish); it stays zero on the even coordinates (the odd neighbors are even). Nilpotence forces that fixed vector to vanish. Therefore B N⊆N∩4L=4N, the last equality following from the direct sum. This proves B^ceil(s/2)N=0. The intersection of J with the odd-polynomial submodule is B-invariant, and B is injective and hence bijective on it. Thus the polynomial trajectories are in their stable image by this same linear bound.

A constructive modular decoder starts at n=ceil(s/2) in the family with the correct mod-4 class. For successive j=0,…,s−3, add 2^j to n iff the count's bit j+2 is wrong. The distance law proves the new index fixes exactly that bit without touching lower ones. This locates a witness with n≤ceil(s/2)+2^(s−2)−1. It does not imply comparable size for an exact count witness.
