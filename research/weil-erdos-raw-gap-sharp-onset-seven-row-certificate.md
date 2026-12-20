# The raw dyadic seam minimum enters its two-word regime at L=17

The [two eventual minimizers](https://github.com/eliottcassidy2000/math/blob/c9d966aa7c8bd2050c8d62834138a90e6d72fb9c/research/weil-erdos-raw-dyadic-seam-exact-two-minimizers.md) are the exact minimizing pair at **every L≥17**, and L=16 fails. Thus the sharp onset in minimal dyadic depth is **m=19**. The proof uses a seven-row dominance certificate rather than a quantitative version of Perron localization.

Use A:(u,v,w)→(4u,6v,v), B:(u,v,w)→(v,4(u+w),4u), and compressed read g=(2,−3,2). Let z_n=(u_n,v_n,w_n)=(0,4,0)B^n. The seven minimal rows at length n≥16 for componentwise order **within each fixed zero pattern** are z_n, z_(n−1)A, and 4^(n−1) times these five:
```
(4,0,0), (0,4,4), (0,6,1), (1,4,0), (3/2,1,0).
```
Zero patterns matter: dominance across different patterns would discard nonzero minima after a later zero test.

## Induction

At n=16 propagate the original three starts, pruning componentwise within a zero pattern after each letter. It gives precisely the seven rows; direct replay also shows that z_16 has a unique marked word. For the induction, the five scaled boundary rows give the next five boundary rows after pruning, and every full-support child of a boundary row has all entries at least 4^(n−1). It is strictly dominated by z_(n+1). On the full-support pair, the A and B children of z_n are the next two listed rows. For x=z_(n−1), the extra children xAA and xAB are dominated by xBA and xBB respectively: use 4u>v and 2(u+w)<3v on x. In the second comparison only the v-coordinate ties. These inequalities hold on z_k for k≥15 by checking k=15,16,17 and using the positive cubic recurrence z_(k+3)=4z_(k+1)+16z_k. The inequality z_(n+1)<4^(n−1) coordinatewise propagates from n=16,17,18 by the same recurrence (the exponential bound is a strict supersolution).

Among full rows, the separate u and v minima are u_n and v_n, and the w minimum is u_n. For the first two statements compare the two listed full rows using the same inequalities. For the third, z_(n−1)A has w=u_n and z_n has w=4u_(n−1)>u_n. A full row with u=u_n and v=v_n must have come by B, since all A-child v-values exceed v_n. Its predecessor has v=v_(n−1) and u+w=u_(n−1)+w_(n−1), hence dominates z_(n−1) and equals it. The unique simultaneous minimizing word therefore propagates from n=16. The minimum u+w propagates from simultaneous minimizers of u,v, since either child has u+w=4u+v; there are exactly two such children. Then the next v minimum is attained only by B from those two, and the following u minimum likewise only by B. Boundary positive coordinates are larger. Consequently for an AB ending and L≥22 the minimum nonzero read 16u_(L−2) has exactly the advertised words B^(L−2)AB and B^(L−5)ABBAB, both from start 10.

## Excluding the other terminal types

For a suffix of length j, put n=L−j. In the following table the full-row lower bound is a u_n+b v_n; the boundary lower bound for a **nonzero** read is c·4^(n−1). The bounds follow from the [short terminal columns](https://github.com/eliottcassidy2000/math/blob/35cdaf172e4beaf375d71b848b1a1fb0df8ae308/research/heraclitus-erdos-omission-sharp-nonzero-dyadic-seam-gap.md), the invariant inequality u/v≤3/2 where v>0, and the positive-coordinate bounds above.
```
suffix       j    a     b     c
A            1    0     4     4
ABB          3  160    16    16
ABBB         4    0   160    64
ABBBB        5  896    64    64
ABBBBB       6 2304  1280  1280
at least 6 B 6 1536   576   576
```
Every displayed bound exceeds 16u_(L−2) at L=22,23,24. Propagate all inequalities by the positive recurrence, or its strict exponential supersolution for the boundary column. This accounts for every ending other than AB when L≥22. In particular it avoids extrapolating a brute-force census to the infinite tail.

The finite exact integer replay for L=16,…,21 gives minima 47710208, 147849216, 432013312, 1363148800, 4093640704, 12364808192. For each length there are two words. At L=16 both start 10: BBABBBBBBBBABBAB and BBABBBBBBBBBBBAB, differing from the proposed eventual words. At L=17 through 21 the words are exactly the eventual pair. To reproduce the finite replay, begin from (4,0,0), (0,4,4), (0,4,0), recursively apply both displayed integer maps without pruning, and retain all nonzero absolute minima of 2u−3v+2w, plus the count of exact hits on z_16. The dominance base can be replayed with the same maps and after-each-step pruning. This is the reference digit model, not the unrestricted Erdős problems.
