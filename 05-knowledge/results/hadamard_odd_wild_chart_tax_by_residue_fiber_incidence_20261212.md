# A finite-field incidence criterion for the exact odd-prime chart tax

In the wild Grassmann repair model the hidden rank-r direct summand of (Z/p^E)^(r+s) is queried by the maximum membership depth of a primitive vector. Put q=p^s. [The unknown-chart pivot construction](https://github.com/eliottcassidy2000/math/commit/476e3d81323fddd12f8a193a46510cc4616b5d30) costs Er(q−1)+(q−1)/(p−1). [Euler makes this sharp for all binary depths](https://github.com/eliottcassidy2000/math/commit/6ac2b975068d729256f499f9387d7f1d20128d95) using cube tilings. Here is a different rigidity test that works over odd palettes without any cube-factorization hypothesis.

**The upper bound is exact whenever r≥2, E≥2 and**
```
Er(p−1) < p (p^r−1)/(p^(r−1)−1).
```
In particular this proves exactness for E=2 and every r≤(p+1)/2, and for every fixed pair E,r with Er≤p+1. The criterion is independent of the output rank s. For example, a plane with two output coordinates at p=3 and E=2 costs 36 instead of the known-chart 32; r=3,s=2,p=5,E=2 costs 150 instead of 144.

## Proof: force a shallow query using the missing residue fibers

Use the least-depth adversary and fix the surviving summand L*. Every informative rejection is assigned to the projective line of the first nonzero digit of the queried vector modulo L*. As in Euler's construction, with one fixed lift per quotient line the relevant hyperplanes are the rank-r summands contained in W=L* plus that lifted line. Distinct slices use disjoint rejected queries. In the chart transverse to this lifted line, each relevant query excludes either an empty set or a congruence cylinder
```
w·u = b mod p^t,    where v_p(b)=t−1;
```
w=0 is the surviving graph. A cylinder of depth t≥2 has primitive u, because the whole probe is primitive and its quotient residue vanishes.

Suppose a slice has no shallow cylinder (no rejection at depth zero). Then in each nonzero residue fiber w mod p=w0, a cylinder can contribute only if w0·u=0, and covers exactly p^(-(t−1))≤1/p of that fiber when it contributes. This follows by evaluating the independent higher coordinates of w along the primitive u. Every member of a nonzero fiber has to disappear. Summing the fractional coverage over the p^r−1 nonzero fibers, each cylinder contributes to at most p^(r−1)−1 such fibers. If h denotes the number of informative rejections assigned to the slice, its weighted incidence bound is
```
sum_j p^(1−t_j) ≥ (p^r−1)/(p^(r−1)−1),
h ≥ p (p^r−1)/(p^(r−1)−1).
```
Empty cylinders contribute zero; overlap cannot weaken the bound. With the displayed criterion a slice with at most Er(p−1) queries therefore needs a shallow rejection.

Now rotate the chart to use the residue direction of that shallow probe as the complement. The probe excludes **no** graph in the rotated chart. Every other graph apart from L* still must be excluded, using probes in this same projective output slice. The scalar cyclotomic lower bound needs Er(p−1) queries to leave just one graph, even for a fixed cover that avoids the survivor ([proof](https://github.com/eliottcassidy2000/math/commit/3f8463f7fc4b3a93c2b43a832852b5aa2a8031e9)). Thus the slice needs Er(p−1)+1. Multiply by (q−1)/(p−1) slices to match the pivot upper bound.

The two forcing mechanisms are complementary: the binary theorem detects rigidity of an exact tiling (a cube decomposition); this theorem detects insufficient incidence mass in outer residue fibers. The inequality does not assert optimality outside its range.
