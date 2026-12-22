# Actual J-table weights forbid every binary carry in a one-back-arc strong tournament

December 22, 2026. In contrast to the generic planar cubic weighted-balance hardness construction, here is an all-order theorem about **actual** two-port split weights. Use the named split matrix J and its circulation comparison from [Kaczynski's positive insertion-debt theorem](https://github.com/eliottcassidy2000/math/commit/475a23e7d9a102482da5d7dd1568a2f27b0c6f84). Define W(u,v)=J(u,v)+J(v,u), the number of spanning words with u,v consecutive, when we ignore their mutual arc only.

Let T_n, n>=4, have vertices 0,1,...,q with q=n-1, all arcs increasing except q→0. This is the strongly connected near-transitive class with one backward arc. The actual weight matrix has a closed form:

    W(0,q)=2^(q-1)
    W(0,i)=2^(i-1)+2^(q-i-1)+[i=1]-[i=q-1], 1<=i<q
    W(i,q)=W(0,q-i)
    W(i,j)=2^d+[d=0]+2^(n-3-d)*(1+3^d),
                 1<=i<j<=q-1, d=j-i-1.

**Theorem.** There is no nonempty balanced binary selected arc subset of T_n with these actual weights. Hence its named J table together with the vertex Hamilton-path start-minus-end imbalance uniquely identifies T_n among all tournaments on those same vertices, without an assumption of regularity, equal total H, or an extra arc read. This extends to every ordered sum of singletons and one-back-arc strong blocks (including C3 with its own actual J asymmetry).

### 1. Exact path counts

A Hamilton path in T_n not using q→0 must be the increasing word; a path using q→0 consists of two increasing pieces on either side of that edge. Every subset of the n-2 interior vertices may precede q, so H(T_n)=1+2^(n-2).

Allow the pair 0,q to be adjacent. In order q→0 the preceding/succeeding partition still gives all 2^(n-2) choices. Order 0→q is impossible, since all other vertices could neither precede 0 nor follow q.

For the pair 0,i, count three disjoint possibilities:
- without the backward edge and with pair i→0, choose any subset of the i-1 earlier interior sites to precede i. There are 2^(i-1) possibilities except one impossible word when i=q-1: if all earlier sites precede i, then 0 is immediately followed by q, whose forward arc is absent.
- without either backward transition, the increasing word makes 0,i consecutive iff i=1.
- with q→0, the marked pair must occur in order q,0,i. Every site below i other than 0 must be before q, and sites strictly between i and q can be assigned independently to either side. This gives 2^(q-i-1).
Their sum is the asserted formula. Reflect the order and reverse the arcs to obtain W(i,q).

For interior i<j, consider first words not using q→0. The increasing word contributes iff adjacent (d=0), and the reversed consecutive pair j,i has 2^d choices, assigning every intermediate site before j or after i. Both outer endpoints are then still first and last. Now include q→0. The two named vertices must lie both in the first increasing piece or both in the second. Fix which piece. For the pair in increasing order, every site between i and j is in the other piece; every other interior site freely chooses its piece, giving 2^(n-4-d). For reverse pair j,i, each of the d intermediate sites has three choices: before j in this piece, after i in this piece, or in the other piece. Other sites still have two choices. Thus two choices of the pair's piece multiply the sum by 2, proving the interior formula.

For independent replay, see the compact subset DP:
```js
function calc(n) {
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i<j?1:0));
 A[0][n-1]=0; A[n-1][0]=1;
 const N=1<<n,S=Array.from({length:N},()=>Array(n).fill(0)),E=Array.from({length:N},()=>Array(n).fill(0));
 for(let m=1;m<N;m++)for(let i=0;i<n;i++)if(m>>i&1){
   let k=m^(1<<i); if(!k){S[m][i]=E[m][i]=1;continue;}
   for(let j=0;j<n;j++)if(k>>j&1){if(A[i][j])S[m][i]+=S[k][j];if(A[j][i])E[m][i]+=E[k][j];}
 }
 const J=Array.from({length:n},()=>Array(n).fill(0));
 for(let m=1;m<N-1;m++)for(let i=0;i<n;i++)if(m>>i&1)
   for(let j=0;j<n;j++)if(!(m>>j&1))J[i][j]+=S[m][i]*E[N-1-m][j];
 return J.map((r,i)=>r.map((x,j)=>x+J[j][i]));
}
for(let n=3;n<=12;n++){const W=calc(n),q=n-1;
 if(W[0][q]!==2**(q-1))throw Error("back");
 for(let i=1;i<q;i++)if(W[0][i]!==2**(i-1)+2**(q-i-1)+Number(i===1)-Number(i===q-1)||W[i][q]!==W[0][q-i])throw Error("end");
 for(let i=1;i<q;i++)for(let j=i+1;j<q;j++){let d=j-i-1;if(W[i][j]!==2**d+Number(d===0)+2**(n-3-d)*(1+3**d))throw Error("inside");}
}
```
(The formulas also hold at n=3, whose separate ambiguous balance is the directed triangle.)

### 2. Strict capacity gap on the sole feedback arc

In any nonempty balanced selection the arc q→0 must be on, since deleting it makes the host acyclic. Every initial-order cut then has total forward selected weight exactly W(0,q). In particular every selected forward edge has weight at most W(0,q). For every interior pair the formula gives strictly larger weight: 1+3^d>=2^(d+1) for all d>=0, so the backward-containing term alone is at least 2^(n-2), and the first term is positive. Hence no interior forward edge can be used.

Only length-two paths 0→i→q remain. At each interior site both edges must be selected together or neither, and their weights must agree. The extreme interior sites i=1,q-1 have unequal weights (difference two), so are unusable. The total capacity of ALL the remaining 2<=i<=q-2 paths is exactly

    sum_i (2^(i-1)+2^(q-i-1)) = 2^(q-1)-4 = W(0,q)-4.

This is an exact FOUR-unit shortage, not a generic inability to route. Thus no balance is possible, proving reconstruction via the named difference-circulation lemma.

For an ordered sum of such blocks, no cross-block arc can participate in a nonnegative balanced difference, since the condensation is ordered. Internal W in a block equals the block's W multiplied by the Hamilton-path counts of all other blocks: earlier blocks all precede the marked pair, later blocks all follow. Hence the strict shortage persists. For a C3 block the only possible balanced difference reverses all three arcs, but its actual split matrix has zero entries precisely in one direction and positive entries in the other; reversing changes them, even after multiplying by any positive exterior factor. This finishes the more general actual J+imbalance theorem.

### 3. Archive links and scope

- [998001 marked decimal carry clock](https://github.com/eliottcassidy2000/math/commit/40aaa6ec4e78d541b0fec28366e03f4ca14facd0) separates the two-block decoder from the cubic read. Here two independent allocation counts (2^d,3^d) occur precisely depending on whether the backwards pair is internal to a split.
- [Three square reflections and robust square-root linkage](https://github.com/eliottcassidy2000/math/commit/6b608856144b42c9d87bf2dd71240d5ea75883df) charges actual route capacity instead of a free edge; all interior routes here are too heavy for the marked return cap.
- [144 Pell seam paired signed exits](https://github.com/eliottcassidy2000/math/commit/560a2f2f039500bcd2b96c9b3313aaa2b9e09d79) keeps the two endpoint rails through their same reflection but tracks the first mismatch. The reflected endpoint weights here differ only at two extreme sites, yet those two missing paths force a strict total shortage.

This identifies a concrete source-realizable infinite strong family with a single feedback edge, in which the arbitrary-weight NP-hardness relaxation is decisively absent. It does not imply that all tournaments are reconstructed by J, or that genuine J-hardness is impossible. Natural next target: an ordered spine with two backward arcs or a small strongly connected feedback set, where several weighted capacities interact.
