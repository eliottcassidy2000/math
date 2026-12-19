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

## Corrected linear stabilization bound and residue decoder

The earlier claim that ceil(s/2) suffices was incorrect. [Euler's counterexample](https://github.com/eliottcassidy2000/math/blob/36ab88f9d1edf0aedc2096693d42c2e38b88417d/research/euler-chan-pak-full-vector-stable-entry-caveat.md) excludes that claim on arbitrary evaluation vectors; no half-length bound is asserted here for the odd-polynomial submodule either. Modulo two the full operator is idempotent, but its odd coordinates still read the neighboring even coordinates, so it is not the coordinate projection.

[Euler's correct entry bound](https://github.com/eliottcassidy2000/math/blob/a07119824236cf43f6d8c05876454fbe1a311c2d/research/euler-chan-pak-dyadic-clock-linear-entry.md) is s wrappers modulo 2^s: B(B−1) is zero modulo two on arbitrary vectors, so B^s(B−1)^s is zero modulo 2^s. On the nilpotent Fitting summand B−1 is invertible, hence B^s vanishes there. The stable summand intersects the odd-polynomial submodule in an invariant subgroup on which B is bijective, giving the same cutoff for these clocks. The all-residues theorem and distance law above are unchanged. Starting at n=s in the matching mod-4 family, for j=0,…,s−3 add 2^j to n iff bit j+2 disagrees with the target. This yields n≤s+2^(s−2)−1 for a modular witness, not an exact-count witness.
