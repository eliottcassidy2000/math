# Order-nine cospectral triangle flips by an integer moment port

The [rational symmetric-port test](https://github.com/eliottcassidy2000/each-problem/commit/1fbb8779fd7636565e239ab775ac51a47d870d58) can be classified at order nine without building any characteristic polynomial. For regular tournaments, a fixed cyclic triangle gives a particularly small integer port.

Let A=[[E,B],[-Bᵀ,D]], with the triangle first, and set m=n−3. Regularity gives B1=0 and D1=Bᵀ1. Let u and v be the differences of rows 0 and 1 of B from row 2, respectively, considered as column vectors. Put G=I_m+11ᵀ/3. Then a legal reversal is cospectral if and only if
```
uᵀ D ((3I+11ᵀ)D)^(j−1) v = 0    (j=1,3,…,m−1).
```

## Why the moment port is exact

Discard the common all-ones kernel direction; no assumption about its nullity is needed. In its orthogonal complement, the triangle contrast plane is orthogonal to exterior vectors represented as w(x)=(-(1ᵀx)1_3/3,x). Their scalar-product matrix is G. By regularity the exterior skew form pulled back through w is G D G: expand w(x)ᵀA w(y) and use D1=Bᵀ1 and 1ᵀD1=0. In an orthonormal exterior chart the skew operator is therefore G^(1/2) D G^(1/2). The mixed triangle-contrast rows are unchanged by this orthonormalization, since their sums are zero. Reversal changes only the skew rotation on the plane. By the two-dimensional determinant test, equality of spectra is equivalent to vanishing of the antisymmetric part of its exterior resolvent port.

Only odd powers of the exterior skew operator contribute to that antisymmetric part. The contrast row differences u,v span the two coordinates in which to measure it, even if their read vectors are dependent. For each odd j their scalar matrix element is uᵀD(GD)^(j−1)v. Clearing 3^(j−1) gives the integer test above. The characteristic polynomial of the m-dimensional exterior skew operator is even (m is even), so Cayley–Hamilton expresses every later odd power in terms of the first m/2 odd powers. This use of Cayley–Hamilton is a dimension bound, not a computation of any individual characteristic polynomial.

## Exact normalized census at n=9

Fix the cyclic triangle 0→1→2→0. Each row of B has exactly three plus signs, so there are 20³ attachment triples. Group them by their six column sums and join to the six outside named scores of each of the 2¹⁵ exterior tournaments D. The regularity equations are exactly this join. It produces the following counts of normalized labelled boards:
```
Regular completions                         576800
Odd moment j=1 vanishes                     162080
Odd moments j=1,3 vanish                    126080
Odd moments j=1,3,5 vanish                  126080
```
Thus **two reads suffice throughout the regular order-nine bank**, while one is insufficient. The third read is redundant in this bank by exact exhaustion, not by an all-order identity. Counts are for labelled inputs with that triangle and direction fixed, not isomorphism classes. Among the 126080 cospectral inputs the change Δ(6J−C) is 0 for 100160, +768 for 12960, and −768 for 12960. Thus 25920 cospectral reversals are detected at degree six, and the only nonzero normalized level-six magnitude is 4/945. No nonregular census is claimed.

```js
const replay=()=>{
const mask=[];for(let b=0;b<64;b++){let v=0;for(let i=0;i<6;i++)v+=b>>i&1;if(v===3)mask.push(b);}
const dict=new Map();const vals=b=>Array.from({length:6},(_,i)=>(b>>i&1)?1:-1);
for(const a of mask)for(const b of mask)for(const c of mask){
 const A=vals(a),B=vals(b),C=vals(c),q=A.map((x,i)=>x+B[i]+C[i]),key=q.join(",");
 const u=A.map((x,i)=>x-C[i]),v=B.map((x,i)=>x-C[i]);
 (dict.get(key)??dict.set(key,[]).get(key)).push({A,B,C,u,v});
}
const dot=(a,b)=>a.reduce((v,x,i)=>v+x*b[i],0);
const mult=(a,b)=>a.map(r=>b[0].map((_,j)=>r.reduce((v,x,k)=>v+x*b[k][j],0)));
const evalM=(u,M,v)=>u.reduce((z,x,i)=>z+x*dot(M[i],v),0);
const E=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E.push([i,j]);
const counts=[0,0,0,0], outside=[0,0,0,0], examples={}, gap={}; let nonzero=0;
const analyze=A=>{const S=mult(A,A),T=mult(S,A);let C=0,J=0;for(let i=0;i<9;i++)for(let j=0;j<9;j++){C+=S[i][j]**3;J+=A[i][j]*S[i][j]*T[i][j]}return 6*J-C};
for(let m=0;m<32768;m++){
 const D=Array.from({length:6},()=>Array(6).fill(0)),s=Array(6).fill(0);
 for(let k=0;k<15;k++){const [i,j]=E[k],v=m>>k&1?1:-1;D[i][j]=v;D[j][i]=-v;s[i]+=v;s[j]-=v;}
 const bank=dict.get(s.join(","));if(!bank)continue;
 let used=0;outside[0]++;counts[0]+=bank.length;
 const Q=D.map(r=>r.map((x,j)=>3*x-s[j])),Q2=mult(Q,Q),M3=mult(D,Q2),M5=mult(M3,Q2);
 for(const {A,B,C,u,v} of bank){
 if(evalM(u,D,v)!==0)continue;used=Math.max(used,1);counts[1]++;
 if(evalM(u,M3,v)!==0)continue;used=Math.max(used,2);counts[2]++;
 if(evalM(u,M5,v)!==0)continue;used=3;counts[3]++;
 const outer=[A,B,C],body=[[0,1,-1],[-1,0,1],[1,-1,0]].map((r,i)=>r.concat(outer[i]));
 for(let i=0;i<6;i++)body.push(outer.map(r=>-r[i]).concat(D[i]));
 const phi=analyze(body),before=body.map((r,i)=>r.reduce((u,x,j)=>x===1?u|(1<<j):u,0));
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)body[i][j]*=-1;
 const delta=analyze(body)-phi;
 gap[delta]=(gap[delta]||0)+1;if(delta)nonzero++;examples[delta]??=before;
 }
 for(let i=1;i<=used;i++)outside[i]++;
}
return {counts,outside,nonzero,gap,examples}
};
console.log(replay());
```
