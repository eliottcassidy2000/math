# Ordered Frobenius rank at every depth: a ribbon handle cancels a single return

This extends [Shannon's translation voltage rule](./shannon_frobenius_ordered_rank_voltage_transport_20261212.md) and [Gauss's first signed improvement](./gauss_frobenius_first_signed_rank_gain_odd_primes_20261212.md). Once all invertible affine changes of the top digit are allowed, the exact obstruction is not just a voltage: it is whether the comparison ribbon surface has a handle.

## 1. A general one-digit theorem

Let A,B be two permutations of the same base set, with p-sheeted lifts whose fiber maps are translations of an odd prime field F_p. Fix the base labeling and allow arbitrary bijections independently in each top fiber when comparing the two lifts. In a joint orbit O of <A,B>, put D=A^(-1)B and write a,b,c for the counts of cycles of A,B,D there. Let
```
g = (|O|+2−a−b−c)/2.
```
Let k count the A- and B-cycles in the orbit whose lifted returns are nonidentity. The exact minimum rank of the matrix difference upstairs is
```
p · rank below + (p−1) · #{joint orbits with g=0 and k=1}.
```
An invertible affine map in each top fiber already attains the arbitrary-bijection optimum.

### Proof

Form the oriented ribbon graph with A-cycles as black vertices, B-cycles as white vertices, and one edge for each base label. Rotate black half-edges by A, white half-edges by B^(-1). The face boundaries alternate B and A^(-1), so have count c and are indexed by D-cycles. The Euler characteristic gives the displayed genus. Equivalently the medial graph has one vertex per base label, edges for A and B steps, and disks for the three kinds of cycles. Removing the interiors of all disks gives an oriented genus-g surface with boundary that retracts onto that graph.

For clarity, edge label transport on the graph can realize any assignment of boundary conjugacy classes compatible with the surface relation: choose a spanning tree and label its edges by the identity; assigning the other edges is exactly a representation of the fundamental group of the graph. The surface presentation has the product of all boundary loops, times g commutators, equal to identity (cut the surface along generators and arcs to its boundary, as in the standard [surface presentation](https://pi.math.cornell.edu/~hatcher/AT/ATch1.pdf)). Thus prescribed group elements for the boundaries can be used whenever their product with those commutators is one. The A and B boundary products need only belong to their originally prescribed conjugacy classes. Indeed on one cycle, two edge assignments are related by vertex-fiber gauges exactly when their return products are conjugate: choose a conjugating gauge at the first point and propagate along the cycle. The A- and B-cycles can first be gauged independently; conjugate the entire constructed pair afterward to place A in its given frame. The remaining change for B is an allowed top-fiber relabeling.

Each nonidentity prescribed A/B return is a p-cycle. In the affine group of F_p every nonzero translation is conjugate to every other by a scale. If k=0, all boundaries can be identity. If k≥2, choose k nonzero increments summing to zero (use inverse pairs and, for odd k, the triple 1,1,−2). All D-boundaries can then have identity return. If k=1 and g>0, the one translation is a commutator in the affine group: reflection conjugates translation by u to translation by −u, and −2 is invertible. Put the inverse of the return in a handle commutator and set every D-boundary to identity. These constructions use only affine labels.

If k=1 and g=0, the product of the D-boundary elements must cancel a p-cycle, up to conjugation. In the symmetric group on p points the permutation rank p−number of cycles is subadditive under composition (equivalently it is transposition length). Thus the sum of D-boundary ranks is at least p−1. The bound is attained by putting the inverse translation on any chosen one of the D-boundaries and zero on the others. Finally a base D-cycle with return permutation W contributes p−c(W) to the rank above *in excess of* p times its base contribution. This proves the exact formula. If the charged boundary can be assigned to a base cycle already moving, the support of the disagreement is not increased beyond its mandatory full lift.

## 2. The affine clock has a permanent rank gain after the first handle

Let R_h be the minimum rank for A_+=(1+p)x+1 versus the digitwise B_+=I+N+e_0 on h digits, over all prefix-preserving labelings. On h digits A_+ is one cycle (via the principal-unit coordinate 1+px); the field-side model is the unipotent shift on the augmented vector with constant lowest digit 1. Its cycles all have length L_h equal to the smallest power of p strictly bigger than h: (I+N)^(p^j)=I+N^(p^j) and the initial coordinate is nonzero. Thus the number of B-cycles is b_h=p^h/L_h.

At a fixed lower comparison of rank R, the joint ribbon surface is connected, with 2g=R+1−b_h. A's return is always nonzero on the next digit. If h+1 is a power of p, the B-returns are nonzero as well, and the one-digit formula gives pR. Otherwise all B-returns are zero and the only possible penalty p−1 occurs at R=b_h−1. The lower rank R is always ≥b_h−1 by the cycle-count difference. It cannot pay to increase R to acquire a handle: an increase by at least one costs p upstairs, more than the p−1 possible saving. Hence the optimal recurrence is
```
R_(h+1)=pR_h + (p−1) [h+1 not a power of p and R_h=b_h−1].
```
Starting with R_1=0, every level before the first return growth has R_h=b_h−1=p^(h−1)−1. At h=p one gets R_p=p^(p−1)−p. At and after this depth R_h>b_h−1, and the gap stays positive because b_(h+1)≤p b_h. Thus the exact all-depth answer is
```
R_h(affine)= p^(h−1)−1                for 1≤h<p;
             p^(h−1)−p^(h−p+1)       for h≥p.
```
In particular for base 3 at any h≥3 this is 2·3^(h−2), not the translation-only 3^(h−1)−1.

The same choices attain the minimum Hamming support at all levels. At depth 2, one A-cycle has to become p B-cycles, each of which must contain a changed successor, so at least p edges change. The genus-zero construction achieves p by charging one face. After that, if a charge is needed it can always be placed on a previously nonfixed relative cycle. All originally fixed base sites then remain fixed on their whole lift, and every previously wrong site has p wrong lifts. Thus the Hamming cost is p^(h−1) for h≥2, with the rank minimum achieved in the same coherent tower.

## 3. The linear clock is a sum of affine strata

For A=(1+p)x and B=I+N, the optimum preserves the zero first-digit block whenever h≥2. If it does not, two blocks at depth 2 exchange zero with nonzero first digits; on each such block one map is identity on the next digit and the other a p-cycle. This costs at least 2(p−1)p^(h−2)>p^(h−1) in rank under all lifts, above the already known translation upper bound. The same argument excludes an optimum that crosses zero in the remaining zero subtree. Within a nonzero digit block, after fixing the first digit, the remaining clock is the affine clock with offset equal to that nonzero digit. Offsets on opposite sides can be aligned by multiplying the later digit vector on the field side by a nonzero scalar, without changing the permitted prefix maps. Division by p on the zero block gives the linear problem again.

Consequently, if R_h(linear) denotes its optimal rank, R_h(linear)=(p−1) sum_(j=1)^(h−1) R_j(affine). For h≥p+1 this simplifies to
```
R_h(linear)= (1−p^(2−p)) p^(h−1) + (p−1)(2−p).
```
Below that it agrees with the translation formula. The same optimal tower retains Hamming cost p^(h−1)−p for h≥2. In base 3 on 19,683 addresses the affine case has Hamming/rank **6,561/4,374** and the linear case has **6,558/4,372**. These are exact under all prefix-preserving relabelings, not the free-relabeling metrics.

Three archive routes: [the three-cusp monodromy audit](https://github.com/eliottcassidy2000/math/commit/7ea9b1a9ed7979a7de15aafd282dc7a312ac4e44) suggested keeping the relative boundary permutation; [the Čech vertex-gauge correction](https://github.com/eliottcassidy2000/math/commit/775b27700ae10518d5e88d2f6c37436901c24004) supplies the abelian limit of the spanning-tree construction; [the planar-Jacobian common-coordinate test](https://github.com/eliottcassidy2000/math/commit/d40bde5797f99533d186bd520547eb96a8589260) motivates keeping the prefix frame instead of optimizing each finite level independently.
