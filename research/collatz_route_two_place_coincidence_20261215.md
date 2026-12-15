# Collatz inverse routes: exact coincidence at 3 and separation at 2

**PROVED** (elementary, for fixed words of Syracuse inverse letters). **FINITE-EXACT** cross-check below. **Not** a new density bound, full Collatz proof, or construction of an absolute shtuka.

## Source and scope of the dictionary

[Banthia, routing to prescribed ternary sets](https://github.com/anotb/collatz-density/blob/main/additive-routing/collatz-routing.tex#L3766-L3853) uses the inverse letters below. A ternary digit is spent at each inverse odd step, and the total number of halvings controls real height. The [repository](https://github.com/anotb/collatz-density) reports a newer two-stage construction with a positive-density bound. The lemma here concerns only comparisons between **specified** inverse words; it does not reproduce or extend the density theorem.

On the other side, the [annotated rational abc reading edition](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/main/RationalAbc/UniformTransfer.md) separates a preliminary prime uniform in subsequent numerators/relations from a final prime imposing vanishing on every compatible representative. In the [archived project-11 code](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M56484.lean#L78-L101), `null` forms a weighted subspace using intersections, and `v285448` asks one evaluation to kill that subspace. The reading edition's standalone proof is conditional and uncompiled; [MIT's checks](https://math.mit.edu/~drew/alpoge-anon-claude/project-11/index.html) concern the original Lean statements and proofs, not the annotated rewrite or a definition of absolute shtuka.

The project [same-address Collatz atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md) and the [three 27s](../05-knowledge/results/chanpak_lrc_two_edit_ports_20261123/FILLER-COLLATZ-27.md) already require the affine offset in addition to the clock. Here the offset, domain ball and output-side itinerary let us compute exactly when **two** routes are indistinguishable by a given test, including when the clocks differ.

## Exact two-place collision law

Put J_a(x)=(2^a x−1)/3 for a>=1. For w=(a_1,...,a_k) in application order write
F_w=J_{a_k}...J_{a_1}, E_w=sum a_i, and F_w(x)=(2^E_w x−B_w)/3^k.
Along the word update (E,B,P) to (E+a,2^a B+P,3P), starting at (0,0,1).
Its full 3-adic domain is precisely the one class 2^E_w x=B_w mod 3^k. Indeed the displayed final formula gives necessity, and integrating backward from an integral final value with J_a^{-1}(y)=(3y+1)/2^a gives integrality of every intermediate over Z_3. For positive odd integer seeds in that class the intermediate values are positive odd integers, and these are genuine accelerated inverse steps. Pure doubling letters are not included.

Let w,v have lengths k>=l, with compatible domain classes, and write the common domain x=c+3^k t. The output difference is
D(t)=b+u t, where b=F_w(c)−F_v(c) and u=2^E_w−3^(k−l) 2^E_v.
For r>=1 put g=min(r,v3(u)), taking v3(0)=infinity. Then:
- If 3^g does not divide b, there is no collision mod 3^r.
- Otherwise there are exactly 3^g solutions t mod 3^r, all in one class mod 3^(r−g).
- In particular if k>l, u is a unit, so there is exactly one class at each r, coherently lifting to one point of Z_3. At equal depth and different clocks, v3(u)=0 for odd E_w−E_v and 1+v3(E_w−E_v) for nonzero even difference, by lifting the exponent for powers of 4. Equal clocks make the difference constant.

These counts also hold on the progression of odd seeds: restriction to that progression fixes t mod 2 and has no effect on the relative ternary density. The formula follows by dividing the elementary linear congruence by 3^g.

For the binary test, remove the maximal common **suffix in inverse application order** (the common outer maps), of total clock S. If the remaining words are both nonempty with differing outer letters a and d, then on **every** odd seed
v2(F_w(x)−F_v(x)) = S+min(a,d).
In fact all interior 2-adic outputs are odd, and the difference at the first mismatched outer letters is (2^a y−2^d z)/3 with y,z odd. Applying the shared outer maps rescales the difference by 2^S/3^(suffix length). This binary conclusion deliberately excludes the case where removing the common suffix exhausts either word. It does not require the ternary condition for its own validity in Z_2.

Consequently, for such a pair, the relative density on the common odd domain of agreement modulo 2^h 3^r is zero when h>S+min(a,d); otherwise it is exactly the ternary density above. This is a statement on one and the same seed, not an assumption of independence between trajectories.

### Hostile witness

Use w=(1,2), v=(1), and x=2+9t. The two outputs are 1+8t and 1+6t, respectively. The ternary comparison succeeds in exactly one class t=0 mod 3^r, at every r. Even on positive **odd** x, the two outputs never agree modulo 4, because t must be odd. The 3-adic exact collision x=2 itself is not an odd seed. Thus a compatible tower of single-place equality tests, with actual affine transport at that place, does not supply a common arithmetic equality. The required sidecar here is the output-side marked itinerary; the proof uses both it and the affine map, not address or height alone.

## Reproduction

Enumerate all 120 words with lengths 1..4 and letters 1..3. Find each domain representative c by the displayed congruence and enumerate unordered pairs with compatible domains. For each r=1..4, enumerate t=0..3^r−1 and replace t by t+3^r if necessary to make c+3^k t odd. Evaluate both original affine formulas with integer arithmetic. Counts: 724 compatible pairs, 624 unequal-depth and 100 equal-depth; the exact ternary count matches at all 2,896 pair/precision tests. For pairs where neither word is exhausted by suffix removal, the binary valuation matches at all 75,360 evaluated seeds.

A comparison worth carrying downstream is **retaining the action map, tested contents, and common source separately**. At this interface the Collatz route transports an affine scalar through unequal precision; the project-11 certificate acts on a whole subspace with a uniform prime-selection condition. Neither the local affine action nor the accompanying collision law gives a semilinear Frobenius map, a modification linking two fibers, or a simultaneous arithmetic return.
