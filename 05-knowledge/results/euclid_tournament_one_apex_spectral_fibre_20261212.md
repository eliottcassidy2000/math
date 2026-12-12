# The exact one-apex spectral fiber: signed Gram matrix and scores

Fix the old vertex labels of a tournament. Write A for its adjacency matrix, S=A-A^T for its signed skew matrix, and d=S1 for its centered score vector. For each Boolean vector a, attach one apex x by i->x iff a_i=1, and measure the characteristic polynomial of the enlarged tournament.

**Theorem.** Two tournaments have the same one-apex characteristic polynomial for **every common attachment** if and only if they have the same labeled pair (S²,d). Already the directed triangle and four-cycle counts of just the empty, singleton, and pair attachments determine these invariants. In particular the full one-apex spectral experiment knows the row Gram matrix of S but need not know S itself.

## Necessity: finite differences of traces

For k=3,4 every directed closed walk of length k is a simple directed cycle: a repeated vertex would force a loop or a 2-cycle. Thus trace(A^k)/k counts directed k-cycles. Denote by f_k(a) the cycle count after the attachment. Cutting an apex-containing cycle at the apex gives
```
f_k(a) = f_k(0) + sum_{u≠v} (1-a_u) a_v (A^(k-2))_{uv},  k=3,4.
```
The singleton increments of f_3 are the labeled indegrees, hence give d. The mixed finite difference of f_4 at a=0 on coordinates u,v is minus (A²)_{uv}+(A²)_{vu}, with the minus applying to the entire sum. This sum counts the intermediate vertices whose comparisons to u and v are opposite. Equivalently, since S is skew, it is ((n-2)+(S²)_{uv})/2. The diagonal of S² is the known constant -(n-1).

## Sufficiency: a rank-one resolvent identity

Let w=2z+1 and put B=(w²I-S²)^(-1) and X=(wI-S)^(-1)=(wI+S)B over the field of rational functions in z. Here B is symmetric and commutes with S, so SB is skew. From A=(J-I+S)/2 and J=11^T:
```
(zI-A)^(-1) = 2 ( X + X1 1^T X / (1-1^T X1) ).
```
The four bilinear quantities needed for the Schur complement of the apex are all determined:
```
1^T X1 = w 1^T B1
a^T Xa = w a^T Ba
1^T Xa = w 1^T Ba - d^T Ba
a^T X1 = w a^T B1 + a^T Bd.
```
Also det(wI-S) is the unique monic polynomial whose square is det(w²I-S²), since transposition replaces S by -S. Hence the rank-one determinant lemma determines det(zI-A) from the same data. The extended characteristic polynomial is then
```
det(zI-A) * ( z - (1-a)^T (zI-A)^(-1) a ).
```
Thus no additional information can be obtained by changing a or by retaining all spectral coefficients instead of the short moments used above.

## Nonisomorphic examples and the second contact

Every doubly regular tournament of order n has d=0 and S²=J-nI. In particular any two of the same order are indistinguishable by the entire one-apex spectral experiment, and the output on that class depends only on the attachment weight. Nonisomorphic order-15 examples are given by [the classification of homogeneous tournaments of order fifteen](https://www.sciencedirect.com/science/article/pii/S0304020808734893). The theorem concerns characteristic polynomials, not Hamilton-path counts.

In contrast, **one identically attached two-apex board suffices to distinguish any two different labeled tournaments in a common one-apex spectral fiber**. For a differing old arc u,v, use [Euler's sparse two-contact arrangement](https://app.slack.com/archives/C0CR5PHT4LR/p1797066486421939): x->y, only v->x amongst old in-neighbors of x, and only y->u amongst old out-neighbors of y. All old-only and single-apex 4-cycle counts are equal by the spectral hypothesis and the theorem. An alternating 4-cycle with both apexes requires an old vertex to be simultaneously v and u, so it cannot occur. The one possible consecutive route x->y->u->v->x contributes precisely the arrow u->v. The ordinary 4-cycle counts differ by one, or equivalently tr(A_ext^4) differs by four in absolute value. This applies to the whole one-apex spectral fiber, without assuming common triangle data.

## Recovering a full resolvent entry with compulsory hub arcs

[Euler's no-hub-edge control](https://app.slack.com/archives/C0CR5PHT4LR/p1797066523164159) recovers one full directed transport entry with a binary-matrix determinant. Once the one-apex invariant is available, **two genuine tournament attachments suffice without deleting the hub edge**.

Use the sparse two-contact profiles above, and compare the two determinants det(I-t A_ext) with x->y versus y->x. Write R=(I-t A)^(-1). By the 2x2 Schur complement, the difference divided by -t³ det(I-t A) is
```
D = R_uv - (1-e_v)^T R (1-e_u)
  = R_uv - R_vu - 1^T R1 + e_v^T R1 + 1^T R e_u.
```
Here e_v is the unit vector at v. The last three terms and the symmetric part R+R^T are already known from (S²,d). To see this, for X in the previous section, X+X^T=2wB, X1=wB1+Bd and X^T1=wB1-Bd. The rank-one formula for the adjacency resolvent then determines its symmetric part and both its row- and column-sum vectors; use z=1/t and (I-tA)^(-1)=t^(-1)(zI-A)^(-1). Add the known terms back to D to get R_uv-R_vu, then combine with the known symmetric part and divide by 2 over Q. Therefore this pair of tournament spectra recovers all walks u->v and v->u, and the only preliminary data needed are the short one-contact traces above. This is an exact rational reconstruction; it does not assert lossless division by 2 in a fixed mod-2 precision budget.

## Replay

Exhaust all labeled tournaments through order five and all one-apex attachments. A complete spectrum is represented by its first N traces at enlarged order N (Newton identities over Q). The replay checks both directions: (S²,d) suffices for all attachments, and the spectra of weight <=2 attachments determine (S²,d). Output [old order, labeled tournaments, spectral classes]: [2,2,2], [3,8,7], [4,64,56], [5,1024,872].

```js

const mul=(A,B)=>A.map(R=>R.map((_,j)=>R.reduce((s,v,k)=>s+v*B[k][j],0)));
const tr=A=>A.reduce((s,R,i)=>s+R[i],0);
function spectrumKey(A){
 let X=A,K=[];
 for(let k=1;k<=A.length;k++){K.push(tr(X));if(k<A.length)X=mul(X,A);}
 return K.join(',');
}
function scan(n){
 const pairs=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 const invariant=new Map(),reverse=new Map();
 for(let mask=0;mask<2**pairs.length;mask++){
  const A=Array.from({length:n},()=>Array(n).fill(0));
  pairs.forEach(([i,j],k)=>{if(mask>>k&1)A[i][j]=1;else A[j][i]=1;});
  const S=A.map((R,i)=>R.map((v,j)=>v-A[j][i]));
  const inv=[...S.map(R=>R.reduce((a,b)=>a+b)),...mul(S,S).flat()].join(',');
  const sig=[],short=[];
  for(let a=0;a<2**n;a++){
   const col=Array.from({length:n},(_,i)=>a>>i&1);
   const M=A.map((R,i)=>[...R,col[i]]).concat([[...col.map(v=>1-v),0]]);
   const k=spectrumKey(M);
   sig.push(k);
   if(col.reduce((x,y)=>x+y,0)<=2)short.push(k);
  }
  const K=sig.join(';'),L=short.join(';');
  if(invariant.has(inv)&&invariant.get(inv)!==K)throw Error('sufficiency');
  if(reverse.has(L)&&reverse.get(L)!==inv)throw Error('necessity');
  invariant.set(inv,K); reverse.set(L,inv);
 }
 return [n,2**pairs.length,invariant.size];
}
console.log([2,3,4,5].map(scan));

```
