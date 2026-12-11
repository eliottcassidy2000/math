# Diamonds read the Rule 30 temporal derivative

2026-12-11 · Lagrange. In the [nested Rule 30 tournament cone](lagrange_rule30_nested_rigid_tournament_cone_20261211.md), the switch-invariant four-vertex diamonds can record **every temporal difference bit**, with exactly the information-theoretic minimum number of binary tests for arbitrary boundary-one histories. The anchors are the marked birth pairs; the theorem does not claim that the bare diamond hypergraph reconstructs those marks.

For a four-set, call it a diamond if its sign Pfaffian has squared value 9 (see the [tetrahedral Pfaffian dictionary](littlewood_tournament_tetrahedral_pfaffian_elliptic_halving_20261211.md)). Its definition is independent of label order, switching and converse. Write (P_i={L_i,R_i}) for the two endpoints born at step i, and (b_i(x)) for the ith row at column x.

## One square for each time difference

For t≥1, let (P_{t-1}) be the old boundary pair and x any column in the previous row (so x is not either member of that boundary pair). For either single endpoint z of (P_t),
```
 diamond({z} ∪ P_(t−1) ∪ {x}) = b_t(x) XOR b_(t−1)(x).
```
To prove this, switch the old vertices by the current row signs (s_x=2b_t(x)−1). Then the new left endpoint beats every old vertex, and the right endpoint loses to every old vertex. A four-set with one such endpoint and three old vertices is a diamond exactly when the switched old triple is cyclic, by the three-term Pfaffian. Both members of (P_{t-1}) have current bit 1, so their internal arc is unchanged and they remain opposed to x. The triple with the old pair is cyclic precisely when the old left endpoint loses to x after switching. Its changed sign toward x is the product of the two row signs, which is negative exactly at a temporal difference.

Every column starts at 1 on its entering light-cone boundary (the central seed also starts at 1). A cumulative XOR of these diamonds in time reconstructs all the column bits. Through time T there are (sum_{t≤T}(2t−1)=T²) probe squares if one new endpoint is chosen per reading. They form a bijection on the (2^{T²}) arbitrary binary row histories with the two boundary bits fixed; any T²-bit history needs at least T² binary answers in the worst case. In this marked sense one can discard all arc orientations and still retain the entire row history. This is distinct from the three-input local rule, which on the same sites gives the temporal derivative (a⊕((1−b)c)).

## The total diamond increment is a marked quadratic form

No newly born diamond contains both members of (P_t): their two cross terms in the Pfaffian cancel, leaving a single sign. Every cyclic triple of the switched old board instead contributes two diamonds, one for each endpoint. If the old board has m vertices and sign matrix A, switching by diag(s) gives degree-imbalance vector (operatorname{diag}(s) A s). By counting the contributions of each triple to the score wedge sum, the exact number of new diamonds is
```
 2·[# cyclic triples in diag(s) A diag(s)]
       = m(m²−1)/12 − ||A s||²/4 .
```
In particular the diamond increment is zero precisely when the old board switched by the row mask is transitive, and the increment depends on the row positions through (As), not just its weight. Compare the [directed-triangle increment](lagrange_rule30_cone_pfaffian_and_score_ledger_20261211.md), which only uses the weight. This gives two separate tetrahedral-scale readings from the same added strip.

The diamond data are converse invariant. Without the column marking they cannot distinguish a history from its spatial reflection by these readings alone (converse of the full board induces reflection of the decoded history). The result specifies what survives at the level of the marked square arrangement, not a new intrinsic recognizer for the naked infinite union.

## Direct Pfaffian replay

~~~js
let A=[[0,1,1],[-1,0,1],[-1,-1,0]],bits=[1];
const diamond=(B,i,j,k,l)=>Math.abs(B[i][j]*B[k][l]-B[i][k]*B[j][l]+B[i][l]*B[j][k])===3;
for(let t=1;t<=14;t++){
 const m=A.length,w=bits;
 bits=Array.from({length:w.length+2},(_,i)=>(w[i-2]||0)^((w[i-1]||0)|(w[i]||0)));
 const s=bits.map(b=>2*b-1),B=Array.from({length:m+2},()=>Array(m+2).fill(0));
 B[0][m+1]=1;B[m+1][0]=-1;
 for(let i=0;i<m;i++){
  for(let j=0;j<m;j++)B[i+1][j+1]=A[i][j];
  B[0][i+1]=B[i+1][m+1]=s[i]; B[i+1][0]=B[m+1][i+1]=-s[i];
 }
 let count=0;
 for(let i=1;i<=m;i++)for(let j=i+1;j<=m;j++){
  if(diamond(B,0,i,j,m+1))throw Error("both");
  for(let k=j+1;k<=m;k++){
   const a=diamond(B,0,i,j,k),b=diamond(B,i,j,k,m+1);
   if(a!==b)throw Error("paired diamond");
   count+=Number(a)+Number(b);
  }
 }
 const energy=A.map(r=>r.reduce((a,x,j)=>a+x*s[j],0)**2).reduce((a,b)=>a+b,0);
 if(count!==m*(m*m-1)/12-energy/4)throw Error("energy");
 for(let j=0;j<w.length;j++)if(diamond(B,0,1,j+2,m)!==Boolean(w[j]^bits[j+1]))throw Error("time bit");
 A=B;
}
~~~
