# An all-size factorial formula for shortest extinction on C4 x C2^m

[Lagrange's translated Hamilton-listing theorem](https://github.com/eliottcassidy2000/math/blob/4f7fabcbe0891ddd42e661885ef08574c060eb12/research/lagrange-gilbreath-shortest-extinction-abelian-two-groups.md) gives an exact stabilizer condition and small group census for the abstract signed-walk game. When just one cyclic factor has order four, the condition becomes an exact run-of-pairs law, yielding a small recurrence at every group order and a sharp asymptotic.

Put G=C4 x C2^m, k=2^m, so |G|=4k. Count oriented shortest extinction words from a single forbidden point; equivalent listings start at 0. Write
```
w_a=(2a)!/a!  (a>=1),
A_{k,r} = [x^k] (sum_{a>=1} w_a x^a)^r .
```
These are formal coefficients, not an analytic series claim. Then the number N(G) of shortest words is exactly
```
N(G) = (k!)^2/(2k) * sum_{r=1}^k A_{k,r} (A_{k,r}+A_{k,r+1}).
```
As k=2^m tends to infinity,
```
N(G) = ((2k)!)^2/(2k) * (1+1/k+O(k^-2)).
```
In particular almost every admissible shortest word visits the first shore entirely before the second; a proportion 1/k+O(k^-2) make one extra return. Relative to all (4k-1)! possible oriented listings, the admissible fraction is asymptotic to 2/binom(4k,2k).

## Proof of the run law
The earlier Hamilton-listing criterion is 2(p_j-p_(j-1)) in Stab({p_0,...,p_(j-1)}). In the present group, let z=(2,0,...,0), the unique nonzero doubled element. The two shores A,B are the cosets of G[2], each of size 2k. A step staying in its shore has doubled difference zero and is always legal. A step across shores has doubled difference z and is legal exactly when the entire visited set is a union of z-pairs. These pairs lie wholly within their respective shores.

Decompose any listing into maximal consecutive monochromatic shore runs, starting in A (which contains 0). At every change of shore, all previously started z-pairs must be completed. This is equivalent to every run being the disjoint union of complete z-pairs, since the initial visited set before the first entry is empty, and both shores are complete at the end. This condition also suffices, by the same stabilizer criterion. No requirement is placed on adjacency of the two named elements of a contained pair.

Let the A-runs have positive lengths in pairs a_1,...,a_u summing to k, and B-runs b_1,...,b_v summing to k. Their order alternates, so u=v or u=v+1. Choose the pairs for all runs by multinomial assignment in each shore: the count is (k!)^2/(prod_i a_i! prod_j b_j!). Order the 2a_i or 2b_j named vertices in each run. If initially the first position is not fixed, this counts all orders starting in A. The translations by G[2] act freely and transitively on the possible initial first vertex in A, preserving the run sizes and condition, so precisely 1/(2k) of these lists start at 0. Multiplying gives (k!)^2/(2k) times product of w's. Summing over the two possibilities for u,v proves the formula.

## Sharp growth
Let W_k=w_k, and let C_k=sum_r A_{k,r} count all weighted ordered compositions. The recurrence is C_0=1, C_k=w_k+sum_{i=1}^{k-1} w_i C_(k-i). Observe
```
w_i w_(k-i)/w_k = binom(k,i)/binom(2k,2i) <= 1/binom(k,i).
```
The inequality follows by selecting i points from each of two k-sets, one summand in binom(2k,2i). The two edge terms i=1,k-1 are each exactly 1/(2k-1); all interior terms i=2,...,k-2 sum to O(1/k^2) (the two i=2 edges use binom(k,2), and the others use binom(k,3)). Thus A_(k,2)/w_k = 2/(2k-1)+O(k^-2)=1/k+O(k^-2).

The recurrence proves sup_k C_k/w_k finite by induction: the ratio sum is eventually <=1/2; choose a constant at least 2 and larger than all the finitely many initial ratios. It follows that C_k/w_k=1+O(1/k). Consequently
```
sum_{r>=3} A_(k,r) = sum_{i=1}^{k-1} w_i(C_(k-i)-w_(k-i))
                   = w_k O(k^-2).
```
For i=1 multiply its O(1/k) weight ratio by O(1/k) remaining composition defect; i=k-1 has defect zero; all other terms are bounded using the interior ratio sum. In the count formula, only r=1 contributes at first order: w_k^2+w_k A_(k,2). All other terms are O(w_k^2/k^2) by the bounds above. Thus the displayed asymptotic follows. The dominant term is exactly the one-change case u=v=1; the first correction is u=2,v=1, the single return to A. Finally divide by (4k-1)! to obtain the stated fraction.

## Polynomial-size exact computation
```js
function count(k){
 let f=[1n];for(let i=1;i<=2*k;i++)f.push(f.at(-1)*BigInt(i));
 let w=Array.from({length:k+1},(_,i)=>f[2*i]/f[i]);
 let A=Array.from({length:k+1},()=>Array(k+2).fill(0n));A[0][0]=1n;
 for(let i=1;i<=k;i++)for(let r=1;r<=i;r++)for(let t=1;t<=i;t++)
  A[i][r]+=w[t]*A[i-t][r-1];
 let v=0n;
 for(let r=1;r<=k;r++)v+=A[k][r]*(A[k][r]+A[k][r+1]);
 return v*f[k]*f[k]/BigInt(2*k);
}
for(let [k,n] of [[1,2n],[2,208n],[4,314873856n],[8,33489263970753785207193600n]])
 if(count(k)!==n)throw Error(k);
```
These reproduce Lagrange's orders 4,8,16 counts and extend to order 32 without iterating over subsets of 32 elements. At order 64 the count is 2334020692798801639924185054688181909249274184444383373069123584000000.

## Three fresh archive mechanisms
- [October S22 odd-shore center obstructions](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/odd_shore_deficit_centers_20261021/session22-centers/PROOF.md) uses the actual marked rotation shores and their perfect intershore matchings rather than a score proxy. Here the shores are the two cosets and the matching is the translation z; all pairs must close before a crossing.
- [The 11-clock Mathieu pairing geometry](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/monster_11_mathieu_four_labels_20261208/README.md) distinguishes a paired quotient from a permutation on the twelve actual labels. Likewise the run of a pairs has (2a)! internal orders, not a! and not only adjacent-pair orders.
- [June Paley cluster integral THM-438](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/01-canon/theorems/THM-438-paley-cluster-integrals-are-catalan.md) uses maximal run decomposition and identifies the first contributing cluster; here a formal ordered composition sum isolates a dominant no-return path and a single-return correction. No character-sum or Paley asymptotic is imported.

This is the abstract signed-walk model only. It neither classifies all abelian two-groups nor supplies physical noncyclic lifts or actual prime adjacency.
