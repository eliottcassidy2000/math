# Quintic path counts vary: an exact cubic-denominator correction

[Euler's quartic count](https://github.com/eliottcassidy2000/math/blob/b2b61c5add34410813ce262ebec173cf865afc08/05-knowledge/results/euler_symmetric_quartic_paths_exact_reciprocal_remainder_20261212.md) is universal across irreducible polynomials of fixed degree and field size. In degree five this universality breaks. Over F4 the counts on a fixed ordered support are **102,106,110,114** with respective frequencies **24,72,72,36** among the 204 irreducible quintics. The difference is not a choice of path labels. Over F8 a separate cubic-denominator census gives five values 2726,2734,2742,2750,2758, with frequencies 168,1008,2520,2184,672.

For any even field and irreducible quintic f, define J(f) as follows. For every monic cubic g=X³+sX²+tX+u, let r=aX²+bX+c be the inverse of f modulo g. Count g in J iff
```
a ≠ 0,      ac+sab+ta²+b² ≠ 0.
```
Then the exact number of weighted symmetric paths on the fixed support is
```
Q²(Q−1)² − J(f).
```
Only Q³ modular inversions of size three are required; no path enumeration or conditioning on random reciprocals is needed.

## Reciprocal flag and two cancellations

Use the derivative-normalized trace model from the quartic proof. Write the projective trace weight as t0 and its inverse as g(theta), with g monic of degree ≤4. The first two prefix tests on the weight are simultaneously good for Q³(Q−1) projective weights (fresh Hankel moments); reciprocity asks the same of the inverse. For g of degree below five, the initial moments of the weight are the first Laurent coefficients of r/g when f r+1 is divisible by g, since
```
t_poly/f = r/g + 1/(fg).
```
The second term does not reach any of the first three coefficients. For a cubic denominator, expansion gives m0=a, m1=b+sa, m2=c+sb+(s²+t)a, so the two conditions for the weight are exactly the ones defining J(f). Every inverse with degree three fails the inverse first test, and every degree-zero or degree-one inverse fails to have a good first two tests on the weight.

For monic quadratics g the weight passes the first two tests iff f mod g is nonconstant: the inverse numerator r is linear exactly in that case, and the two-by-two Hankel determinant of a coprime linear numerator over a quadratic is nonzero. This contributes one failure of the reciprocal first test for each such quadratic.

A monic inverse g of degree four passes its first test; it fails its second iff h=f mod g has degree at most two. Indeed, in g/f with monic leading moment one, the second determinant is the coefficient of X³ in the remainder after monic linear division of f by g. Write f=(X+lambda)g+h. Since h(lambda)=f(lambda)≠0, the projective inverse weight is represented by (X+lambda)/h modulo f. If deg h≤1 its first three Laurent reads have Hankel rank at most one. For deg h=2 write h as a scalar times a monic quadratic h0. For each h0 and each lambda with h0(lambda)≠0 there is a unique scaling of h, and therefore one monic g: use h(lambda)=f(lambda).

The first moments of this weight are those of r0/h0, where r0=(X+lambda) f^(-1) mod h0 (up to an irrelevant nonzero scalar). This follows from the same Bezout identity with error term (X+lambda)/(f h0), which does not affect the three reads. The numerator is coprime to h0; the two weight tests pass exactly when r0 is nonconstant. If f mod h0 is constant it is always nonconstant; otherwise it is constant at exactly one lambda, namely the root of the linear remainder. That lambda is allowable since f mod h0 is a unit. So for h0 the degree-four contribution equals Q−(# distinct field roots of h0)−[f mod h0 nonconstant]. Adding the degree-two contribution cancels the last subtraction exactly. Summing over all monic quadratics gives Q³−Q², since the sum of their numbers of roots is Q². The remaining failure count is J(f). Subtraction from Q³(Q−1) gives the claimed formula.

Thus the first genuinely polynomial-dependent term in this sequence lies in a cubic inverse-remainder count, not in the gross number of trace weights. The Q4 formula was independently checked by enumerating all weighted paths, and the Q8 numbers above use the cubic formula only.

```js

function paths(Q,F,n){
 const mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&Q)a^=F}return z};
 const M=Array.from({length:Q},(_,a)=>Array.from({length:Q},(_,b)=>mul(a,b)));
 function y(p,s,a,b){const x=Array(p.length+1).fill(0);p.forEach((k,i)=>{x[i+1]^=k;x[i]^=M[a][k]});s.forEach((k,i)=>x[i]^=M[b][k]);return x}
 let A=Array(Q**n).fill(0);
 function go(p,s){if(p.length===n+1){A[p.slice(0,n).reduceRight((x,k)=>x*Q+k,0)]++;return;}
  for(let a=0;a<Q;a++)for(let b=1;b<Q;b++)go(y(p,s,a,b),p);
 }
 for(let a=0;a<Q;a++)go([a,1],[1]);
 function poly(x,k){const r=[];for(let i=0;i<k;i++){r.push(x%Q);x=x/Q|0;}return r.concat(1);}
 function div(a,b){a=a.slice();for(let j=a.length-1;j>=b.length-1;j--){const c=a[j];for(let i=0;i<b.length;i++)a[j-b.length+1+i]^=M[c][b[i]];}return a.slice(0,b.length-1).every(x=>x===0);}
 const test=Array.from({length:n>>1},(_,i)=>i+1).flatMap(k=>Array.from({length:Q**k},(_,i)=>poly(i,k)));
 const H={},samples={};
 for(let i=0;i<Q**n;i++){const f=poly(i,n);if(test.some(g=>div(f,g)))continue;
  H[A[i]]=(H[A[i]]||0)+1;samples[A[i]]=f;
 }
 return {Q,n,H,samples}
}

function qcount(Q,F,n=5,old=true){
 const mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&Q)a^=F}return z};
 const M=Array.from({length:Q},(_,a)=>Array.from({length:Q},(_,b)=>mul(a,b)));
 const inv=M.map(L=>L.indexOf(1));
 function poly(x,k){const r=[];for(let i=0;i<k;i++){r.push(x%Q);x=x/Q|0;}return r.concat(1);}
 function rem(a,b){a=a.slice();for(let j=a.length-1;j>=b.length-1;j--){const c=a[j];for(let i=0;i<b.length;i++)a[j-b.length+1+i]^=M[c][b[i]];}return a.slice(0,b.length-1);}
 const quadr=Array.from({length:Q**2},(_,i)=>poly(i,2)),cub=Array.from({length:Q**3},(_,i)=>poly(i,3)),lins=Array.from({length:Q},(_,i)=>poly(i,1)),tests=lins.concat(quadr);
 const H={};
 for(let i=0;i<Q**5;i++){
  const f=poly(i,5);if(tests.some(g=>rem(f,g).every(x=>!x)))continue;
  let J=0;
  for(const g of cub){
   const t=rem(f,g),u=rem([0,...t],g),v=rem([0,...u],g);
   const A=t.map((x,k)=>[x,u[k],v[k],+(k===0)]);
   for(let z=0;z<3;z++){
    let k=z;while(!A[k][z])k++;[A[k],A[z]]=[A[z],A[k]];
    const m=inv[A[z][z]];for(let j=z;j<4;j++)A[z][j]=M[m][A[z][j]];
    for(let i=0;i<3;i++)if(i!==z){const r=A[i][z];for(let j=z;j<4;j++)A[i][j]^=M[r][A[z][j]];}
   }
   const [c,b,a]=A.map(x=>x[3]),s=g[2],t1=g[1];
   if(a&&(M[a][c]^M[s][M[a][b]]^M[t1][M[a][a]]^M[b][b]))J++;
  }
  const ans=Q*Q*(Q-1)*(Q-1)-J;H[ans]=(H[ans]??0)+1;
 }
 if(old&&JSON.stringify(H)!==JSON.stringify(paths(Q,F,n).H))throw Error(JSON.stringify(H));
 return H;
}

console.log([qcount(2,3),qcount(4,7),qcount(8,11,5,false)]);
```
