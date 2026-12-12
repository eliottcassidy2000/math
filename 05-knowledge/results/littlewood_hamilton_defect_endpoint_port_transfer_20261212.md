# Hamilton paths through defects: compress to the marked endpoints

Euclid's [integer defect-cycle expansion](https://github.com/eliottcassidy2000/math/commit/dff96646fbe1fc5c052c735d9d41f74c006467a3) records every disjoint cycle collection. There is another exact representation useful when many defects share endpoints: transfer a small matrix of alternating simple paths, then read one squarefree coefficient. If all reciprocal marks meet a vertex cover of size c, the update part has dimension at most 2c, independently of how many pairs are marked. At one common vertex this also gives a direct parity formula with no cycle collections.

## Exact integer transfer from a resolved tournament

Work in the commutative square-zero vertex ring Z[x_v]/(x_v²:v∈V), with X=diag(x_v). For adjacency A define W_A=1+1ᵀ(I−XA)⁻¹X1. The resolvent terminates because X contributes at least one new variable at every step. Its u,v entry, after right multiplication by X, counts all simple paths from u to v weighted by the product of their vertex variables; the empty path is not included, but the singleton path is. The coefficient of the product of all variables in W_A is the Hamilton-path count.

Let T be one tournament resolution of a loopless semicomplete matrix A. Let R be the 0/1 matrix of arcs of T whose unordered pairs were reciprocal in A. Thus A=T+Rᵀ and the reciprocal-deleted dual matrix is A*=T−R. Factor R=UVᵀ over Z with r=rank_Q(R) columns, possible by Smith normal form. Put
```
P = (I+XT)⁻¹ X,     Z = I_r − Vᵀ P U.
```
Then the whole polynomial, not just the Hamilton count, satisfies
```
W_A⁻¹ = 1 − 1ᵀP1 − (1ᵀPU) Z⁻¹ (VᵀP1).
```
Both inversions have constant term 1 (or identity). This identity uses signed alternating simple paths of the *tournament* T; no paths in A have to be constructed to form the port entries. If the marked pairs meet a cover C of size c, split R into its rows in C and the entries outside those rows. The latter are supported in the columns C. Hence r≤2c. With all original marked arcs oriented out of a common vertex in the chosen resolution, r≤1, regardless of its degree. One can always choose that resolution for a reciprocal star.

Proof: as in the [Irving–Omar walk determinant](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v32i4p43/pdf/#page=5), W_A=det(I+X) det(I+XA*)/det(I−XA); here A*ᵀ=J−I−A with J=11ᵀ. Indeed I−X Aᵀ=(I+X)(I+XA*−XJ) using X²=0; the same identity with the all-ones update omitted gives W_A⁻¹=1−1ᵀ(I+XA*)⁻¹X1 by the [rank-one determinant lemma](https://discovery.ucl.ac.uk/id/eprint/10101899/1/Sokal_1-s2.0-S0196885812001315-main.pdf#page=107). Since A*=T−UVᵀ, expansion of the resolvent at T yields
```
(I+XA*)⁻¹X = P + P U (I_r−VᵀPU)⁻¹ Vᵀ P.
```
One can check this identity by direct multiplication. This compresses the *defect update*, not the squarefree coefficient extraction, and is not a polynomial-time counting claim.

## Parity transfer and the hub shortcut

Over F₂ let M mark each defective unordered pair symmetrically. For semicomplete A these are reciprocal pairs; for arbitrary loopless binary A include missing pairs too. Then A*=A+M. Factor M=UVᵀ now over F₂ and put Q=(I+XA)⁻¹X. Dividing the two walk determinants instead gives
```
W_A = det(I+X) det(I_r+VᵀQU)   over F₂.
```
This uses Sylvester's identity and applies to all induced subtournaments/subdigraphs at once by setting their deleted vertex variables to zero.

Suppose the marked pairs all touch a common v and let N be the marked neighbors. With e=e_v and a=1_N, M=eaᵀ+aeᵀ. The inner 2×2 determinant is
```
1+aᵀQe+eᵀQa+x_v aᵀQa.
```
Indeed eᵀQe=x_v, and each of aᵀQe and eᵀQa contains x_v, so their product vanishes. Thus the parity is **1 plus the number of simple paths between v and N in either direction, plus the number of simple paths of A−v whose two endpoints lie in N**, all modulo two. The latter term includes each singleton in N. The factor det(I+X) fills exactly the unused vertices when reading the full coefficient. For |N|=1 the singleton cancels the leading 1, recovering the [one-mark parity formula](https://github.com/eliottcassidy2000/math/commit/6480059cb769153e5df5ea1d4930da0bd1388b44).

## Replay

The hub identity was checked on 16,932 labelled tournament-resolution/mark configurations of orders 2 through 5; these count resolutions separately. The integer certificate W_A multiplied by the compressed formula for W_A⁻¹ was checked coefficient by coefficient on another 240 small configurations with arbitrary defect locations.

```js
function paths(A,visit){
 for(let s=0;s<A.length;s++){
  function go(v,S,l){visit(s,v,S,l);
   for(let w=0;w<A.length;w++)if(A[v][w]&&!(S>>w&1))go(w,S|(1<<w),l+1);
  }
  go(s,1<<s,1);
 }
}
function tournament(n,t){
 const A=Array.from({length:n},()=>Array(n).fill(0));let j=0;
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++){
  const d=t>>j++&1;A[u][v]=d;A[v][u]=1-d;
 }return A;
}
let hubChecks=0,portChecks=0;
for(let n=2;n<=5;n++){
 const size=1<<n,E=n*(n-1)/2;
 for(let t=0;t<(1<<E);t++){
  const A=tournament(n,t);
  for(let m=0;m<(1<<(n-1));m++){
   const D=A.map(x=>x.slice());
   for(let i=1;i<n;i++)if(m>>(i-1)&1)D[0][i]=D[i][0]=1;
   let direct=0,formula=1;
   const marked=i=>i>0&&(m>>(i-1)&1);
   paths(D,(s,z,S)=>{
    direct+=(S===size-1);
    formula+=(s===0&&marked(z))||(z===0&&marked(s))||
      (!(S&1)&&marked(s)&&marked(z))?1:0;
   });
   if((direct^formula)&1)throw Error("hub");
   hubChecks++;
  }
 }
 let seed=20261212;
 function random(max){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%max;}
 for(let trial=0;trial<60;trial++){
  const T=tournament(n,random(1<<E)), D=T.map(a=>a.slice()),U=[],V=[];
  for(let u=0;u<n;u++)for(let v=0;v<n;v++)if(T[u][v]&&random(7)<3){U.push(u);V.push(v);D[v][u]=1;}
  const zero=()=>Array(size).fill(0), one=zero();one[0]=1;
  const add=(a,b)=>a.map((x,i)=>x+b[i]), subtract=(a,b)=>a.map((x,i)=>x-b[i]);
  function mul(a,b){const c=zero();for(let i=0;i<size;i++)if(a[i])
    for(let j=0;j<size;j++)if(b[j]&&!(i&j))c[i|j]+=a[i]*b[j];return c;}
  const P=Array.from({length:n},()=>Array.from({length:n},zero));
  paths(T,(u,v,S,L)=>P[u][v][S]+=(-1)**(L-1));
  const total=nested=>nested.flat().reduce(add,zero());
  const a=V.map(v=>P[v].reduce(add,zero()));
  const b=U.map(u=>P.map(row=>row[u]).reduce(add,zero()));
  const M=V.map(v=>U.map(u=>P[v][u]));
  let g=a, corr=zero();
  for(let j=0;j<n;j++){
   for(let i=0;i<U.length;i++)corr=add(corr,mul(b[i],g[i]));
   g=M.map(row=>row.map((p,i)=>mul(p,g[i])).reduce(add,zero()));
  }
  const predictedInverse=subtract(subtract(one,total(P)),corr);
  const W=one.slice();paths(D,(_u,_v,S)=>W[S]++);
  if(mul(W,predictedInverse).some((x,i)=>x!==+(i===0)))throw Error("port");
  portChecks++;
 }
}
console.log({hubChecks,portChecks});
```
