# Three-arm seam: the line-graph pairing has exact period three

[Cauchy's prime-subline-overlap law](https://github.com/eliottcassidy2000/math/commit/44fb74b25303d0df549c58b42abcde01c6888777) identifies a finite direction-gluing read with the rank of I+Adj(L(G)), where G is the graph of complete sublines and L(G) its line graph. This matrix has an integer subdivision law: **adding three edges along a degree-two arm changes only unit Smith factors**. For a two-pole, three-arm seam (a theta graph), the resulting torsion is completely classified by the three residues. This is the exact pairing read for that discrete seam, not a computation of topological homology of a pair of pants.

## From the line graph to the branch equations

Let B be the unsigned vertex–edge incidence matrix of the simple graph. Then I+Adj(L(G))=BᵀB−I. Unimodular elimination of either identity block in
```
                      [ I   Bᵀ ]
                      [ B    I ]
```
shows that the integral cokernel equals that of BBᵀ−I=D+Adj(G)−I, up to added unit factors. At a degree-two interior vertex, the relation is x_(i−1)+x_i+x_(i+1)=0. Solve successively using the unit coefficient of x_(i+1); the sequence is x0,x1,−x0−x1, then repeats. For an arm between two fixed poles, retain the starting value and one arm variable, equate the terminal value to the other pole, and use the next-to-terminal value in the other pole relation. Both depend only on the arm length modulo three, including the case of a single un-subdivided edge. Every elimination is integral and invertible. This proves the subdivision law, in any graph where the marked chain has no other neighbors at its interior vertices.

In particular, for a path of m edge vertices in the line graph there is one free factor precisely when m≡2 mod 3, and no torsion. For a simple cycle of m edges the integer pairing has two free factors when 3|m and a single C3 when 3∤m: the cyclic closing condition is the 2×2 period-three recurrence matrix to the mth power minus identity. So the 27-cycle always has a two-dimensional pairing kernel, unlike the 23- and 89-cycles in characteristics other than three. This is not a Collatz clock identification.

## A complete three-arm table

Let u,v be the two pole values and x_1,x_2,x_3 the first values in the arms. For a length residue r=0,1,2 the terminal value is respectively u,x_i,−u−x_i, and the preceding value is respectively −u−x_i,u,x_i. Equate each terminal value to v. The pole equations are 2u+Σx_i=0 and 2v+Σ preceding_i=0. This gives an explicit five-by-five reduction:

| Sorted residues | Nonunit cokernel factors |
| --- | --- |
| 000 | Z² |
| 001 | Z ⊕ C4 |
| 002 | Z ⊕ C2 |
| 011 | C7 |
| 012 | trivial |
| 022 | C5 |
| 111 | C5 |
| 112 | Z |
| 122 | trivial |
| 222 | C8 |

Here C_a=Z/a. The replay derives these from exact minors, and checks the original line graph on twenty actual length triples at five moduli. The one edge-per-arm restriction for a simple graph is harmless: use lengths at least two, or pad by three as needed.

In Cauchy's gluing setup over F_(p²), the changed Smith multiplicities are controlled by p times the rank of this pairing mod p. The table therefore locates exactly which residue patterns cost a pairing dimension in characteristics 2,5,7, in addition to the permanent free factors. The 111 pattern has a prime-five obstruction: one Z/5 factor. A separate tetrahedral comparison also gives C5: for the K4 edge bank, BBᵀ−I=I+J on the four vertices. That coincidence concerns this read, not equality of the two graphs or a claim about the Petersen graph, absolute shtukas, or Erdős #592.

## Any number of arms

Write n₀,n₁,n₂ for the counts of the three length residues. At a pole the diagonal is now n₀+n₁+n₂−1. If n₀=0, eliminate all first-arm values using the endpoint equations. The remaining presentation is the symmetric two-by-two matrix with diagonal a=n₁−1 and off-diagonal b=n₁−n₂. Its Smith factors are gcd(a,b) and |a²−b²|/gcd(a,b); if both are zero the group is Z².

If n₀>0, the zero-residue arms identify the two pole values. They contribute n₀ first-arm variables but the pole equations see only their sum T. The two equations become
```
 (n₀+2n₁−n₂−1)u + T = 0,
 (2n₁−n₂−1)u − T = 0.
```
Eliminate one arm variable using T. The result is Z^(n₀−1) plus one cyclic factor of order |n₀+4n₁−2n₂−2|, with a zero order denoting a free copy of Z. This shows exactly which counts matter, not the order or the individual lengths of the arms.

## Replay

```js

function theta(a){
 const L=[2,0,1,1,1],R=[0,2,0,0,0],A=[];
 for(let i=0;i<3;i++){
  const eq=[0,-1,0,0,0],s=a[i];
  if(s===0){eq[0]++;R[0]--;R[i+2]--;}
  if(s===1){eq[i+2]++;R[0]++;}
  if(s===2){eq[0]--;eq[i+2]--;R[i+2]++;}
  A.push(eq);
 }
 return [L,R,...A];
}
function factors(A){
 const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
 function det(A){if(!A.length)return 1;return A[0].reduce((z,v,i)=>z+(-1)**i*v*det(A.slice(1).map(r=>r.filter((_,j)=>j!==i))),0);}
 const S=Array.from({length:32},(_,m)=>[0,1,2,3,4].filter(i=>m>>i&1));let g=[1];
 for(let k=1;k<=5;k++){
  let z=0;for(const I of S)if(I.length===k)for(const J of S)if(J.length===k)z=gcd(z,det(I.map(i=>J.map(j=>A[i][j]))));
  g.push(z);
 }
 return g.slice(1).map((a,i)=>g[i]?a/g[i]:0).filter(x=>x!==1);
}

function graph(lengths){
 const edges=[];let n=2;
 for(const m of lengths){let cur=0;for(let j=1;j<=m;j++){
  const next=j===m?1:n++;edges.push([cur,next]);cur=next;
 }}
 return edges.map((a,i)=>edges.map((b,j)=>+(i===j||a.some(k=>b.includes(k)))));
}
function local(A,p,e){
 const q=p**e,md=x=>(x%q+q)%q;
 A=A.map(x=>x.map(md));
 const val=x=>{if(!x)return e;let n=0;while(!(x%p)){x/=p;n++;}return n;};
 const out=[];
 for(let j=0;j<A.length;j++){
  let v=e,r=-1,c=-1;
  for(let a=j;a<A.length;a++)for(let b=j;b<A.length;b++)if(val(A[a][b])<v){v=val(A[a][b]);r=a;c=b;}
  if(v===e){out.push(...Array(A.length-j).fill(e));break;}
  if(v)out.push(v);
  [A[j],A[r]]=[A[r],A[j]];for(let i=0;i<A.length;i++)[A[i][j],A[i][c]]=[A[i][c],A[i][j]];
  const h=p**v;let u=1;while(md(u*A[j][j]/h)!==1)u++;
  for(let i=j+1;i<A.length;i++)if(A[i][j]){
   const s=md(A[i][j]/h*u);
   for(let k=j;k<A.length;k++)A[i][k]=md(A[i][k]-s*A[j][k]);
  }
 }
 return out;
}
const expect={"000":[0,0],"001":[4,0],"002":[2,0],"011":[7],"012":[],"022":[5],"111":[5],"112":[0],"122":[],"222":[8]};
for(const [key,w] of Object.entries(expect)){
 const a=[...key].map(Number);if(factors(theta(a)).join()!==w.join())throw Error(key);
 for(let shift=0;shift<2;shift++){
  const b=a.map((x,i)=>x+3+3*((i+shift)%2));
  for(const p of [2,3,5,7,11]){
   const t=local(graph(b),p,4);
   const good=w.map(x=>{if(!x)return 4;let v=0;while(x%p===0){v++;x/=p;}return v;}).filter(Boolean).sort((a,b)=>a-b);
   if(t.join()!==good.join())throw Error([b,p,t,good]);
  }
 }
}

```
