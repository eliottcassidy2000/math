# Marked apex recursion: exact next-step counts, and the first loss under a second attachment

The apex cycle count describes the action on the choices of outgoing neighbors. It does not in general retain their Hamilton effects across two attachments. Here is a transfer rule that keeps the missing directional information, together with the smallest concrete failure of a seemingly stronger substitute. It applies at every tournament order, but does not prove Chan–Pak.

## 1. All one-apex outcomes form a quadratic cut polynomial

For a labeled tournament T, let s_v,e_v count its Hamilton paths starting and ending at v. For ordered distinct u,v, let Gamma_uv count decompositions of the whole vertex set into two ordered directed paths, the first ending at u and the second starting at v. Both paths are nonempty; either can be a singleton. Add apex z and set x_v=1 iff z→v. Then
```
H(T+z)= sum_v [s_v x_v + e_v (1−x_v)]
        + sum_(u≠v) Gamma_uv (1−x_u) x_v.
```
The reason is exact: delete z from a Hamilton path; it was either the first vertex, the last, or the bridge between two nonempty paths. Thus there is no higher Boolean interaction for one attachment. In particular values on the empty, singleton and two-element masks determine the entire labeled function.

This quadratic records Gamma_uv+Gamma_vu but loses their difference. That difference is not an artificial mark: **it is the metagraph edge-flip derivative**. If u→v in T and T' reverses only that arc, then
```
H(T')−H(T) = Gamma_vu − Gamma_uv.
```
A path that uses this pair consecutively is uniquely cut at the pair, and any path not using it survives unchanged. Thus the one-apex quadratic and the one-flip Hamilton changes jointly recover the directed seam matrix Gamma (given which way the original arc points). The linear part then recovers the start-minus-end imbalance. This is an exact dictionary between two operations on the metagraph, not a claim that their scalar totals suffice.

## 2. The actual quotient and its multiplicities

Let G=Aut(T). G-orbits on the 2^n masks are exactly pointed (n+1)-tournaments whose marked deletion gives T: any pointed isomorphism restricts to an element of G, and conversely. A mask S has stabilizer Aut(T+z,z). For an unpointed class U let d_U(T) count its vertices whose deletion gives T, and m_T(U) the number of labeled masks yielding U, without quotienting those masks. Counting the pointed isomorphisms in both directions gives the exact recursion
```
m_T(U) · |Aut(U)| = d_U(T) · |Aut(T)|.
```
Do not replace the pointed orbits by unpointed classes: several vertex orbits in U can have the same deletion class T. Number-of-pointed-extensions data alone cannot silently remove that ambiguity.

For the distribution by new outdegree k and Hamilton count h, apply Burnside over G just to masks with those two values. For sigma in G, let C_i be its cycles on T. Its fixed masks are exactly unions of C_i. To compute its fixed-mask inventory, identify all x_v on C_i with one binary variable y_i in the quadratic above (reducing y_i²=y_i), and weight each term by z^(sum_i |C_i| y_i) w^(H(T+z)). Averaging these inventory polynomials gives the pointed orbit counts by (k,h). Cycle lengths alone give the z-only inventory prod_i(1+z^|C_i|). The Hamilton refinement needs the placement of the cycles in the directed path-cover comparisons.

## 3. The first compositional failure is already the directed triangle

On the same labels 0,1,2 take the directed triangle C and its converse. Their entire *labeled* one-apex Hamilton function is identical:
```
H = 3+|S|(3−|S|).
```
More explicitly Gamma_uv for C is 2 on its arcs and 0 on the opposite directions: the third vertex can appear before u or after v exactly when u→v. Reversal exchanges these directed entries and leaves the quadratic unchanged.

Now add z with sole outgoing neighbor 0; add w with sole outgoing neighbor 1 among 0,1,2,z. The two completions give **11 and 13** Hamilton paths respectively. This is the smallest labeled collision that separates at a second attachment: orders zero and one have one tournament, and the two labeled order-two tournaments already have distinct one-apex functions (1,3,1,1) and (1,1,3,1) in binary mask order.

## 4. A recursion that really closes for further attachments

For each k retain the tensor of numbers of ordered k-tuples of vertex-disjoint directed paths that together cover T, indexed by their ordered start/end pairs. Paths of length zero at a single vertex are allowed. For k=1 this is the endpoint path matrix; its ordered k=2 marginal gives Gamma.

When r new vertices are supplied with all actual cross comparisons, any Hamilton path restricts to at most r+1 ordered old paths. Enumerate the strings of the new vertices before, between and after these old paths, requiring all interior strings nonempty. Each term is the old tensor entry times the indicators for the specified new internal arcs and the arcs from their string endpoints to the marked old endpoints. This is a bijective finite transfer, not a heuristic. It is also recursive as a *tensor*: to get the k-path tensor after adding one apex, remove that vertex from its one path. It either deletes a singleton, shortens an endpoint, or splits an interior, using precisely the old tensors at k−1, k and k+1 with the marked interfaces. For a prescribed depth r one need not retain all k through n: to predict scalar Hamilton counts after r attachments, k≤r+1 suffices.

The lesson for the integral gluing program is concrete but limited: the correct mark is an ordered pair of endpoints *at every component*, not a scalar return count or the symmetrized one-step filter. This is analogous to [the inverse Collatz clock](./kaczynski_collatz27_odd_cycle_smith_and_elliptic_three_way_20261212.md), where the same projected phase does not license replacing the next marked branch, and [the three-shift packet](./kaczynski_cyclic27_optimal_three_shape_three_shift_bank_20261212.md), where global cancellation relies on keeping which route supplied each local discrepancy.

## Small replay

```js
function H(A){
 const n=A.length, D=Array.from({length:1<<n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)D[1<<i][i]=1;
 for(let s=1;s<1<<n;s++)for(let i=0;i<n;i++)if(D[s][i])
  for(let j=0;j<n;j++)if(!(s>>j&1)&&A[i][j])D[s|1<<j][j]+=D[s][i];
 return D.at(-1).reduce((a,b)=>a+b,0);
}
function apex(A,x){
 const n=A.length;
 return A.map((v,i)=>[...v,1-(x>>i&1)])
  .concat([Array.from({length:n+1},(_,i)=>x>>i&1)]);
}
const C=[[0,1,0],[0,0,1],[1,0,0]],R=C.map((v,i)=>v.map((_,j)=>C[j][i]));
for(const A of [C,R])if(Array.from({length:8},(_,x)=>H(apex(A,x))).join()!=='3,5,5,5,5,5,5,3')throw Error('one apex');
if([H(apex(apex(C,1),2)),H(apex(apex(R,1),2))].join()!=='11,13')throw Error('two apices');
```

Three archive routes: [the original binary-tiling metagraph report](https://github.com/eliottcassidy2000/math/blob/main/06-writeups/research-document-for-mathematicians.md) supplies the running quotient question; [the Chan–Pak exponent-dimension ledger](https://github.com/eliottcassidy2000/math/blob/395537b8edc50a89a42bb7742e61c20828620ab3/05-knowledge/results/chanpak_exponent_dimension_20261117/README.md) distinguishes an arc reversal from realizable adjacency; [the two-cuff marked trace](./kaczynski_one_apex_minimum_defect_decoder_all_permutations_20261212.md) supplies the cycle read that survives even a signed orientation seam.
