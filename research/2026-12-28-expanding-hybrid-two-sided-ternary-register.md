# Expanding hybrid rail grammar: a disjoint backward ternary register and two-sided positive height law

The [width-nine repaired sector](https://github.com/eliottcassidy2000/math/commit/b9f1e043b335fb3c4263238c02f69b5e96923f47) permits contracting and expanding segments. Within the expanding binary hybrid consider only the following two literal loops on shape (0,3,5). Independently replaying all 11-step affine transitions gives:
* A: one mixed-return loop of length 12, r=8, x≡4086 mod4096, x'=(6561x+24650)/4096.
* B: three ordinary 11-step blocks of r=7 each, through (0,5,9),(0,3,6),(0,3,5). Their minimum residues and offsets are (1353,1448),(374,404),(2035,2177) respectively, so the full B loop is of length 33, r=21, x≡6186161481 mod8589934592, x'=(10460353203x+106748967925)/8589934592.

Introduce z=x+10, so the two maps are
    A(z)=3^8 z/2^12,
    B(z)=(3^21 z+3^8·13419415)/2^33.
The affine shift of B is nonzero, and 13419415 ≡1 mod3 (factorization 5·19·141257). Integrality of either formula is exactly its original dyadic cylinder, as numerator odd coefficient gives a unique residue. The two domains are disjoint since A requires even z and B requires odd z. Both maps strictly increase positive z. 

## Strongly separated backward register

Every integer anchor after one loop lies in G=3^8 Z. On G the last loop is uniquely recovered from the valuation of the output:
    v3(z')≥16 for A; v3(z')=8 for B.
The latter follows because 3^13 z+13419415 is a 3-adic unit. For a suffix word w (read chronologically) with total shortcut length h(w) and odd count r(w), its map is (3^r(w) z+C_w)/2^h(w). Its image on 3-adic G is exactly the single residue
    z'≡2^(-h(w)) C_w mod 3^(r(w)+8),
and the affine inverse uniquely recovers the pre-word z in G. Hence all suffix words of a fixed return count, or of any backward prefix-free stopping depth, have disjoint image cylinders. This is a genuine ternary *backward* code, not just one future-anchor congruence. At a physical anchor past the first loop one can reconstruct the entire Guarded prior history uniquely as long as the inverse tests pass.

The analogous future code is the single residue mod 2^h(w) given by integrality. Its cylinders are prefix-free and disjoint, since the two domains differ even mod2 and the affine free-coordinate slopes are odd. Importantly the forward and backward moduli are coprime; these two registers can be combined by ordinary CRT.

## Exact two-sided finite-height theorem

Let H,R≥1 be integer bit and ternary-valuation budgets. Define F_H to be the finite future words stopped at their first cumulative shortcut length ≥H. Define B_R to be the finite past words stopped *backward* from the anchor at their first cumulative odd count ≥R; interpret each in chronological order to obtain the output cylinder. Then
    H≤h(f)≤H+32,
    R≤r(b)≤R+20.
Every pair (f,b) specifies exactly one ordinary congruence class of z modulo 2^h(f) 3^(r(b)+8), and these classes are disjoint over all pairs.

Moreover these classes are not merely p-adic. For a positive integer X satisfying
    2^(H+32)·3^(R+28)≤X/2,
each z=x+10 with X≤x<2X in the CRT class physically realizes the past b AND future f with all anchors positive. Indeed the affine ratios a_i>1, and if b_i is the additive intercept of a map, 0≤b_i/(a_i−1)<48 for both (A gives zero). Therefore any composition with product P has image ≤P(z_start+48)−48 for real positive z_start, and the inverse satisfies z_start≥z_end/P−48. For a nonempty past, P=3^r/2^h, and z_end≥X≥2·3^(r+8)·2^h(f) by the modulus bound, so z_end/P≫58. Thus the entire inverse starts at z_start>10, and subsequent anchors increase. The suffix congruence ensures that each inverse step is integral in G: recursively recover the latest loop via its 3-adic residue and invert; the resulting integer antecedent satisfies precisely the dyadic domain of that loop. This is a literal physical lift.

The number of positive anchors admitting both stopping words in the indicated interval is therefore
    N(X;H,R)=Σ_{f∈F_H,b∈B_R} [ X/(2^h(f)3^(r(b)+8)) + ε_(f,b) ],
    |ε_(f,b)|≤1.
Under the stated budget condition every individual integer count is within a factor 1/2,3/2 of its CRT prediction. In particular
    N(X;H,R) ≍ X · 3^(-8) · 2^(-(1-d2)H) · 3^(-(1-d3)R),
where the absolute implicit constants depend only on the two loops, and
    2^(-12d2)+2^(-33d2)=1,  d2=0.0483322679525778...,
    3^(-8d3)+3^(-21d3)=1,  d3=0.0469808101833355....
Proof: weighted Kraft sums Σ_f 2^(-d2 h(f))=1 and Σ_b 3^(-d3 r(b))=1 follow by iterating the binary splits to the finite stopping lines. The overshoot bounds then yield
    2^(-(1-d2)(H+32)) ≤Σ_f 2^(-h(f))≤2^(-(1-d2)H)
and the analogous ternary bounds with R+20,R. Multiply them and the guard factor 3^-8. The count is sharp up to fixed constants whenever the two finite windows fit in the CRT height budget. Neither a positive infinite word nor any density statement outside this regime is concluded.

## Independent finite checks and consequence for the open infinite address

Nine-to-twelve-bit style projection can miss the *previous* loop; the exact ternary split detects it. For all 729 paired stopping words at H∈{1,12,13,24,33,34,48}, R∈{1,8,9,16,21,22,32}, compute the CRT residue, add one modulus, undo the past map, test each integer intermediate, and replay the future. All checks pass. The proof does not extrapolate this finite sweep; it uses unique backward valuation decoding and exact forward affines. The leading two-adic and three-adic Kraft exponents are genuinely different. Backward histories are not to be sampled as independent fair loop words; their probability weights are 3^(-r(w)), while future cylinders carry 2^(-h(w)).

For context, any putative physical infinite hybrid orbit is strictly increasing and all its late anchors lie in G. It must pass both registers for every finite pair of adjacent windows, yet the displayed sharp count only controls windows whose full CRT modulus fits the physical height. An infinite future exceeds that window budget, so this is not a solution of the positive infinite address problem. The [negative shifted center](https://github.com/eliottcassidy2000/math/commit/6f1e7ac0d46459fe0db81a3059ec7a54e7e2f43a), [finite endpoint constraints](https://github.com/eliottcassidy2000/math/commit/8c5a3d7bdb4a0c043d567f23471d533c97a77b19) and [macroscopic exit law](https://github.com/eliottcassidy2000/math/commit/80403a7ed16ff3606d51cecfdeb759c86065dfae) remain complementary. A forward-only count loses an integral register; a count of both registers still cannot replace the infinite height constraint.
