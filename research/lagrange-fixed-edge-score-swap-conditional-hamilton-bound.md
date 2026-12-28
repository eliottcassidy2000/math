# The fixed-edge score-swap Hamilton increment

Take a uniform labelled tournament and fix an edge pair {u,v}, conditioning its original direction to be u→v. Condition further that reversing it swaps the scores of u and v (and hence preserves the sorted score vector). If e denotes this edge reversal and Z=H/(n!/2^(n−1)), then
```
E[(Z(T^e)−Z(T))² | score swap, u→v] = O(n^(-5)).
```
The conditional increment is symmetric about zero. Thus it is O_p(n^(-5/2)) under this fixed-edge conditional model. This is not an asymptotic distribution, a lower bound, or a claim about a deterministic sequence of differently conditioned edges.

## Balanced-slice norm lemma

For every fixed degree d, restriction of a degree-at-most-d polynomial in independent fair signs to the balanced slice of any even block of m signs increases its squared L² norm by at most a constant depending only on d. Independent signs outside the block are unrestricted.

To see it, expand in Walsh monomials and group the outside variables first, by orthogonality. On the balanced slice the expectation of a monomial on 2k distinct variables is (−1)^k binom(m/2,k)/binom(m,2k)=O_d(m^(−k)), and odd products vanish. This identity follows by averaging the coefficients of (1+t)^(m/2)(1−t)^(m/2) over subsets. In the rectangular Gram block for inside monomials of sizes a,b≤d, a fixed row has O_d(m^(b−s)) columns meeting its support in s sites. Multiply by O_d(m^{−(a+b−2s)/2}) for each entry, giving absolute row-sum bound O_d(m^((b−a)/2)). The transpose column-sum bound is O_d(m^((a−b)/2)). Schur's test gives O_d(1) operator norm, and summing over the finitely many sizes proves the claim. Bounded small m can be absorbed into the constant.

## Application

With skew signs S, u's signed score minus v's is 2+Σ_(w≠u,v)(S_uw−S_vw). A flip changes the two signed scores by −2 and +2, so they swap exactly when the sum vanishes. After changing the fixed signs of the v-coordinates this is a balanced slice of 2(n−2) independent fair signs. Its probability is Θ(n^(-1/2)), independent of the edge orientation.

As in [the hidden-cycle range proof](https://github.com/eliottcassidy2000/math/commit/ea1fa0ab34d29f92c99b67828aa521d170f43637), subtract the degree-two score term and the score-square term with exact coefficient that cancels the disjoint wedges. Both terms depend only on the squared-score sum, so the score swap leaves them fixed. The remainder has total degree-weighted Walsh energy O(n^(-3)), with the part of degree ≥8 having O(n^(-4)), by the [fourth-degree calculation](https://github.com/eliottcassidy2000/each-problem/commit/df3c2ae3a4468edd1f33616937b06c4a9d8e6c17) and the [uniform tail](https://github.com/eliottcassidy2000/each-problem/commit/9f0a68ce37f30c084df1978ad75c44dbb35dec38). Relabeling symmetry divides these weighted energies equally among the binom(n,2) edge influences. Taking the single-edge increment therefore gives unconditioned squared L² bounds O(n^(-5)) below degree 8 and O(n^(-6)) above it. Fixing the edge direction costs at most two. For the low-degree part use the balanced-slice norm lemma; for the high part use the crude conditional-probability loss O(sqrt n), which still leaves O(n^(-11/2)). The stated bound follows. Relabel u↔v after reversing their edge: this preserves the fixed-direction conditional sample law, and exchanges the two Hamilton counts. This proves symmetry.

Archive lenses: [degree-four score cancellation](https://github.com/eliottcassidy2000/each-problem/commit/df3c2ae3a4468edd1f33616937b06c4a9d8e6c17) identifies what to subtract; [Hamilton-neutral triangle reversal](https://github.com/eliottcassidy2000/each-problem/commit/e2a35156cef9d1cd823630400b7846fb579c3626) distinguishes a literal count-neutral edit from preserving scores; [marked deletion moments](https://github.com/eliottcassidy2000/each-problem/commit/3296942313686ca8690ea79e672b129076eb44d5) retain another register independently of the parent score. The fixed-edge conclusion uses none of the extra restrictions of a deterministic traversal.
