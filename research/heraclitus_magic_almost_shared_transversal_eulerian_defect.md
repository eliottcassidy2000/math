# Almost-identical magic-square transversals have an Eulerian, not Gaussian, correction

The [marked-transversal local limit](https://github.com/eliottcassidy2000/math/blob/4ebb8c6ac61252ba5470dddce8e77dd1f749cfe6/research/magic-transversal-local-limit-with-lattice-index-and-finite-defects.md) explicitly sets aside a direction represented by only finitely many cells. Here two permutation transversals P,Q of an n×n array differ in exactly k fixed positions: |P\Q|=|Q\P|=k. Then the common type (1,1) is abundant but the difference direction is sparse, so the stated full-rank bulk hypothesis fails. This is not an application of a full-rank two-transversal Gaussian determinant.

## An exact sparse law

Take N=n² distinct labels. Expose the k labels U_i in P\Q and the k labels V_i in Q\P. The equation that Q and P have the same sum is literally sum U_i=sum V_i. In an unconditional random permutation the 2k labels are uniform without replacement. For k>=2 the probability of equality is
\[
 \frac{1}{N}\frac{\left\langle{2k-1\atop k-1}\right\rangle}{(2k-1)!}+O_k(N^{-2}),
\]
where the bracket is the central Eulerian number (the number of permutations of 2k−1 with k−1 ascents). This says 2/3N for a transposition and 11/20N for a three-cycle, up to the displayed error. For k=1 the same equality would require a repeated physical label and is impossible, not asymptotic to 1/N. In fact two permutations cannot differ at just one row, so k=2 is the smallest actual transversal edit.

**Proof.** First sample with replacement. Replace V_i by N+1−V_i, so the sum of all 2k variables in [1,N] must equal k(N+1). Inclusion-exclusion counts
\[
 \sum_{j=0}^{k}(-1)^j {2k\choose j}{k(N+1)-1-jN\choose 2k-1}
\]
ordered vectors (binomial coefficients outside their range are zero). The leading coefficient in N^{2k−1} is the central Eulerian number over (2k−1)!, by the usual finite-difference formula. For k>=2, imposing any collision between two *physical* labels gives one more independent integer equation, whether the positions are on the same or opposite sides. After identifying the two coordinates, at least one remaining variable still has a nonzero coefficient in the equality of sums. Thus at most O_k(N^{2k−2}) relevant solutions are discarded by the union of collision events, and dividing by (N)_{2k} gives the asserted asymptotic. Nothing about a Gaussian is used for this part.

There is an exact finite result at k=2. Let m=floor(N/2); the numbers of four-label assignments satisfying the equality and all distinct are (4/3)m(m−1)(4m−5) for even N and (4/3)m(m−1)(4m+1) for odd N. Divide either by (N)_4. For each sum, if the first ordered pair is distinct then the second pair cannot meet it in exactly one label, and exactly two orderings of the same pair must be removed. The unordered pair-count histogram has four appearances of each 1,...,m−1, plus one peak m for even N or three peaks m for odd N. Summing four times h(h−1) gives the formulas.

## Conditional count on normal row/column arrays

Let M_n(P) count normal arrays with the row/column targets and P's target, and M_n(P,Q) add Q's target. Using the **uniform finite-exposure comparison** from the linked local-limit argument (applied only to rows, columns and one dense mark P) gives
\[
 \frac{M_n(P,Q)}{M_n(P)}=
 (1+o(1))\frac{1}{n^2}\frac{\left\langle{2k-1\atop k-1}\right\rangle}{(2k-1)!}.
\]
To see the transfer, first expose the 2k labels in the differing cells. After deleting these O(1) positions, the condition of having correct row, column and P sums is still the one-dense-transversal problem: n−k marked cells are left, so its bulk lattice is Z, and the shifted targets are integral and retain row/column total consistency. That finite-deletion argument gives the same conditional success probability up to a factor 1+o(1), **uniformly over the exposed distinct labels**. Uniform relative error is the point: summing over the rare equal-sum assignments preserves a relative error even though the event has order 1/N. This conclusion relies on that analytic finite-exposure estimate; the independent sparse calculation above does not. In particular it is not legitimate just to insert a nearly singular second mark into the full-rank Gaussian formula.

The value 11/20 happens to match the ratio-two contribution in [the Beal frequency comparison](https://github.com/eliottcassidy2000/math/blob/0db280e2ac16e659d9e6a54584feafb72fe4c361/research/heraclitus_beal_odd_table_node_lifts_aliquot_contacts.md). Here it is 66/120, a central Eulerian fraction, not an aliquot weight. The transfer is that a visible scalar loses the rank-defect mechanism, not that the two problems share an enumerator.

Exact finite check for k=2, all alphabet sizes 4 through 200:
```js
for(let N=4;N<=200;N++){
 const a=Array(2*N+1).fill(0);
 for(let i=1;i<=N;i++)for(let j=i+1;j<=N;j++)a[i+j]++;
 const count=a.reduce((z,h)=>z+4*h*(h-1),0),m=N>>1;
 if(count!==4*m*(m-1)*(4*m+(N%2?1:-5))/3)throw Error("two-pair count");
}
```
