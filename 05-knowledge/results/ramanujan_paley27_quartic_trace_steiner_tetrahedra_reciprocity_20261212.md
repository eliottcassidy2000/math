# The four-vertex Paley trace test finds projective ternary sublines

December 12, 2026. Extend [the intrinsic ternary root-line test](https://app.slack.com/archives/C0CR5PHT4LR/p1797097524848449) from three vertices to four. In Paley(Q), Q=3^n with n odd, the four-direction parity read picks out exactly the finite copies of the projective line over F₃. Every noncollinear triple has a unique fourth vertex completing such a block. The blocks are genuine affine tetrahedra and come in two converse tournament types. There are **702** blocks at Q=27, split 351 and 351. A reciprocal map exchanges them with the equally numerous, but disjoint, source/sink-marked affine-line cards.

## 1. The intrinsic signed read and unique fourth vertex

Take four distinct vertices R, and let f(X)=∏_(r∈R)(X−r), with e₂ the sum of its six root pair products. Let W count outside vertices with even outgoing parity to R minus those with odd outgoing parity. Equivalently W=Σ_x χ(f(x)): roots contribute zero and (since there are four signs) incoming or outgoing parity gives the same answer. The elliptic curve y²=f(x) has two rational infinity points, so its trace is −1−W.

In characteristic three, W is the sum of f^((Q−1)/2). Apart from degree zero, only Q−1 and 2(Q−1) contribute, each with coefficient weighted by −1; the latter coefficient is 1 by monicity. For the first, the exponent (Q−1)/2 has n base-3 digits all 1. In the product of the n Frobenius copies of f, getting degree Q−1 forces degree 2 in each digit: at the units the choices 0…4 contain only one number congruent to 2. Continuing digit by digit gives its coefficient as Norm(e₂). Thus
```text
−1−W = a_Q(y²=f) ≡ Norm(e₂) (mod 3).
```
In particular the graph detects e₂=0 without any field labels or labeled subfield.

For three named vertices a,b,c, e₂ of a completion by d is ab+ac+bc+d(a+b+c). If the sum is nonzero, there is exactly one candidate
```text
d = −(ab+ac+bc)/(a+b+c).
```
It is distinct from all three, since substitution d=a gives (a−b)(a−c)≠0, and similarly for b,c. If the sum is zero, the three vertices are an affine F₃-line and their e₂ is the negative of the square of its nonzero step. Then there is no finite completion.

## 2. Why the selected quartets are exact zero-trace tetrahedra

Send one root r to infinity by the fractional-linear change t=1/(x−r). After multiplying the ordinate by t² the curve is
```text
Y² = ∏ over s≠r of [1+(r−s)t].
```
The quadratic coefficient on the right is exactly e₂ in characteristic three. Thus e₂=0 iff the three finite transformed roots have zero sum, iff they form an affine F₃-line. This is exactly the projective F₃-subline characterization of the original quartet. Reflection about a root of the cubic negates it, and −1 is nonsquare; the transformed cubic therefore has trace zero. Consequently W=−1 **over the integers**, not just modulo three, exactly for these quartets.

A selected quartet contains no affine line by the completion test. If such a line-free four-set were affinely dependent over F₃, all four coefficients in a dependence would be nonzero (a three-term relation would give a line). The sum-zero coefficient condition forces two +1 and two −1. Translating to the common midpoint presents a parallelogram as {u,−u,v,−v}. Its e₂=−u²−v² cannot vanish over F_Q with −1 nonsquare, since u,v are nonzero. So the selected blocks are affinely independent.

The count is [binom(Q,3)−Q(Q−1)/6]/4 = Q(Q−1)(Q−3)/24. In the projective completion, adding infinity also completes the affine-line triples, giving one block through every projective triple. Counts at Q=27 and 243 are 702 and 588,060.

## 3. The Catalan determinant and a reciprocal correspondence

Represent the projective F₃-line by four nonzero homogeneous vectors, and put the quadratic character of their pairwise determinants in the off-diagonal skew matrix. For the standard representatives of 0,1,−1,∞, this is a directed triangle with a source or sink; the absolute Pfaffian is 3. Any fractional-linear transformation changes the skew matrix by one common sign and by switching vertex signs (scaling the homogeneous vectors to their chosen representatives). These operations preserve the absolute Pfaffian. In a finite chart the matrix is the Paley skew matrix on the four points, up to a harmless common sign. By [the four-vertex Pfaffian census](https://github.com/eliottcassidy2000/math/blob/bcb0f1f9241e058daa4e4b4209013d8ca0061796/05-knowledge/results/gauss_six_type_64_tiling_quotients_and_catalan_pfaffian_20261212.md), only the cycle-plus-source and cycle-plus-sink types have absolute Pfaffian 3. Thus all selected tetrahedra have the exceptional determinant 9, half of each converse type (negation gives the exchange). Not every determinant-9 card is a selected tetrahedron.

The two families of [affine-line cards](https://github.com/eliottcassidy2000/math/blob/b13ad16ca35c40308180d7551c63a2253b11e9fc/05-knowledge/results/hardy_paley_ternary_line_four_vertex_sampling_and_arc_bijection_20261212.md) match these tetrahedra by a literal involution. Keep the marked apex c and send the other vertices by
```text
x ↦ c + 1/(x−c).
```
The fractional-linear part sends c to infinity, so the other three vertices of a selected tetrahedron become an affine F₃-line. Its inverse is the same formula, and the quadratic character of x−c is unchanged on reciprocation. Hence a source remains a source and a sink remains a sink. Conversely any affine-line card with a source or sink maps to a selected tetrahedron. At 27 the 351 source cards on either side are equinumerous to the arcs, but the line cards and tetrahedra are disjoint. This supplies both a matched operation and an obstruction to treating the two copies as the same four-sets.

## Replay

Node.js: all 2,600 marked-at-zero quartets at 27 and all 9,680 selected marked-at-zero quartets at 243. Translation accounts for the complete selected census. Checks the parity trace, affine rank, motif types and reciprocal line.
```js

const mod=x=>(x%3+3)%3;
function F(n,L){
 const q=3**n, Z=Array.from({length:q},(_,i)=>Array.from({length:n},(_,j)=>Math.floor(i/3**j)%3)), enc=z=>z.reduce((a,b,i)=>a+mod(b)*3**i,0);
 const add=(a,b)=>enc(Z[a].map((u,i)=>u+Z[b][i])), neg=a=>enc(Z[a].map(u=>-u));
 function mul(a,b){const z=Array(2*n-1).fill(0);for(let i=0;i<n;i++)for(let j=0;j<n;j++)z[i+j]+=Z[a][i]*Z[b][j];
  for(let k=2*n-2;k>=n;k--)for(let j=0;j<n;j++)z[k-n+j]-=z[k]*L[j];
  return enc(z.slice(0,n));}
 function pow(a,k){let t=1;for(;k;k>>=1,a=mul(a,a))if(k&1)t=mul(t,a);return t;}
 for(let a=1;a<q;a++)if(pow(a,q-1)!==1)return null;
 const A=Z.map((_,a)=>Z.map((_,b)=>add(a,b))),M=Z.map((_,a)=>Z.map((_,b)=>mul(a,b))),N=Z.map((_,a)=>neg(a));
 return {q,A,M,N,pow};
}
const areas=[];
for(let n of [3,5]){
 let f;
 for(let z=1;z<3**n&&!f;z++)if(z%3)f=F(n,Array.from({length:n},(_,i)=>Math.floor(z/3**i)%3));
 const {q,A,M,N,pow}=f,S=Array.from({length:q},(_,i)=>i===0?0:pow(i,(q-1)/2)===1?1:-1);
 let good=0, checked=0;const type={};
 for(let a=1;a<q;a++)for(let b=a+1;b<q;b++)for(let c=b+1;c<q;c++){
  const E=A[A[M[a][b]][M[a][c]]][M[b][c]];
  if(q>27&&E)continue;
  let sum=0;for(let u=0;u<q;u++)sum+=S[u]*S[A[u][N[a]]]*S[A[u][N[b]]]*S[A[u][N[c]]];
  if((sum===-1)!==(E===0)||mod(-1-sum)!==mod(S[E]))throw Error("trace");
  if(E===0){
   good++;const X=[0,a,b,c],deg=X.map(x=>X.filter(y=>S[A[y][N[x]]]===1).length).sort().join("");
   type[deg]=(type[deg]??0)+1;
   const apex=X.find(x=>X.every(y=>x===y||S[A[y][N[x]]]===1)||X.every(y=>x===y||S[A[y][N[x]]]===-1));
   if(apex===undefined)throw Error("no apex");
   const rec=X.filter(x=>x!==apex).map(x=>pow(A[x][N[apex]],q-2));
   if(A[A[rec[0]][rec[1]]][rec[2]]!==0||!rec.every(x=>S[x]===S[rec[0]]))throw Error("reciprocal card");
   const sp=new Set();for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++)sp.add(A[A[M[i][a]][M[j][b]]][M[k][c]]);
   if(sp.size!==27)throw Error("non-tetrahedron");
  }
  checked++;
 }
 if(good*q/4!==q*(q-1)*(q-3)/24)throw Error("count");
 areas.push({q,checked,good,whole:good*q/4,type});
}
console.log(areas);

```
