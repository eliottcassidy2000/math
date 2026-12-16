# Only two four-hole shapes remain at the million-width octic frontier

At dyadic width **1,048,576**, the frozen minimum-sign four-hole octic problem can only have gap pair **(16,320)** or **(32,192)**. Both admit a strictly feasible *fractional* flip bank at this width, with holes starting at a=96,768, but this does not give a subset of actual flips. This narrows the [four-shape cutoff](https://github.com/eliottcassidy2000/math/blob/838f428ebcee257af36e8181eabac42e1d2d9d2a/research/gilbreath-octic-all-shapes-newton-christoffel-cutoff.md); the [eventual integral construction](https://github.com/eliottcassidy2000/math/blob/c52594191f7edd98277bbe8a85b553780a032639/research/gilbreath-four-hole-octic-eventual-integral-jet-construction.md) concerns a wider board. Neither assertion concerns actual prime gaps.

## The signed capacity test

Let b=131072, the number of pair slots; the holes are a,a+x,a+z,a+x+z with a=2h+e, and signs (+,−,−,+). Compute the local rational jet c at a=e, with u=X^8−1, after removing the all-pairs background from the five reversal moments. The full jet is half the geometric series on b slots plus (1+u)^h c(u), truncated at grade four. The geometric half is integral because binom(b,k+1) is even for k=0,...,4. Multiplication by (1+u)^h is an integer-unimodular translation, so integrality is a local test. This uses the joint-Newton principle from the [translation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/projected-newton-lattice-for-unequal-moment-precision.md), but a further real capacity condition is needed.

If J is the available set of pair slots and T the reversal subset, define the signed moments t_k = 2 sum_(j in T) j^k − sum_(j in J) j^k. Equivalently, t is the translated power-basis version of twice c, plus the powers of the excluded slot indices. For **any** polynomial q of degree at most four,
```
|sum_k q_k t_k| <= sum_(j in J) |q(j)|.
```
For (64,128), eight fixed signed quartics already separate every integral-jet candidate at every translation, even if the right-hand side is inflated to include all b slots. Their roots, written as numerators in units b/24, are in the replay. The four admissible parity/sign types each have 130,976 placements; all 523,904 fail. The exceptional shape (1,16384) instead fails the rank/first-two-moment bounds at all 614,396 placements. The earlier positive-quartic cutoff excludes the other ten shapes, so no result depends on extrapolating the short-gap family.

There is an exact structural dictionary here: the set of fractional signed moments for weights in [−1,1] is the Minkowski sum of the line segments along the moment-curve vectors (1,j,j²,j³,j⁴). The displayed inequality for every q describes that polytope by its support function. If |J|≥5, its facets have normals given by quartics with four distinct roots in J. Indeed a supporting face is free exactly on the columns at roots, and a facet needs four independent free columns; four distinct columns are independent by Vandermonde. Thus this family characterizes the *fractional* relaxation exactly, not merely its positive-square tests.

## Fractional witnesses for both surviving shapes

For a=96,768, partition the board into eight consecutive slabs of 16,384 pair slots, omitting hole-touched slots. Use one signed weight per slab. Number slabs from 0.

| Gaps | Lone plus mask | Fixed slab weights | All absolute weights |
|---|---:|---|---:|
| (16,320) | 10 | slabs 2,3,4 each −3/4 | < 77/100 |
| (32,192) | 5 | slabs 3,4,6 respectively −7/8,−7/8,+7/8 | < 93/100 |

The other five weights solve the five moment equations uniquely. The certificate uses Cramer's rule with exact integer determinants; the strict margin is not a floating-point claim. Taking half of one plus these weights gives genuine fractional reversals strictly between zero and one, but does not round to ±1 signs. The next problem is a *distinct subset* with the five integer binomial moments, not a sharper linear separation at either of these exhibited translations.

## Exact replay (JavaScript with BigInt)

```js
const kmax=4;
function choose(n,k){n=BigInt(n);let r=1n;for(let j=1n;j<=k;j++)r=r*(n-j+1n)/j;return r}
const U=Array.from({length:5},(_,j)=>{let f=[1n,0n,0n,0n,0n];for(let q=0;q<j;q++){f=f.map((_,k)=>f.slice(0,k).reduce((s,c,l)=>s+c*choose(8,k-l),0n))}return f})
function test(x,z,e,report=false){
 const holes=[e,e+x,e+z,e+x+z], hs=new Set(holes);
 const lone=holes.map(i=>i^1).filter(i=>!hs.has(i));
 const touched=[...new Set([...holes,...lone])];
 const C=Array.from({length:7},(_,k)=>touched.reduce((s,i)=>s+BigInt(1-2*(i%2))*choose(4*i,k),0n));
 const A=Array.from({length:7},(_,k)=>holes.reduce((s,i,j)=>s+BigInt([1,-1,-1,1][j])*choose(4*i,k),0n));
 const vals=[];
 for(let m=0;m<1<<lone.length;m++){
  if(m.toString(2).replaceAll("0","").length!==lone.length/2)continue;
  const B=C.map((a,k)=>a+lone.reduce((s,i,j)=>s+BigInt((m>>j&1)*2-1)*choose(4*i,k),0n));
  const H=A.map((a,k)=>2n*a+(k===0?0n:A[k-1]-B[k-1]));
  if(H[0]||H[1])throw Error("zero");
  const c=[];
  for(let j=0;j<=4;j++){
    let v=-H[j+2];
    for(let l=0;l<j;l++)for(let p=0;p<=Math.min(3,j-l);p++)v-=2n*choose(4,p+1)*c[l]*U[l][j-p];
    let d=8n*U[j][j];
    if(v%d)break;
    c.push(v/d);
  }
  if(c.length===5)vals.push([m,...c.map(String)]);
 }
 return vals
}
const b=131072, abs=z=>z<0n?-z:z;
const pow=([n,s,q,u,v])=>[n,s,2n*q+s,6n*u+6n*q+s,24n*v+36n*u+14n*q+s];
const evalp=(c,x)=>c.reduceRight((v,a)=>v*x+a,0n);
const poly=(rs)=>rs.reduce((c,r)=>[0n,...c].map((a,k)=>24n*a-BigInt(b*r)*(c[k]??0n)),[1n]);
const R=[[0,14,18,23],[1,3,10,24],[1,4,20,23],[4,8,15,20],[2,18,23,24],[0,0,5,22],[0,5,21,24],[0,0,17,22]];
const P=R.map(poly).map(c=>{let w=0n;for(let j=0;j<b;j++)w+=abs(evalp(c,BigInt(j)));return [c,w]});
let count=[];
for(const [x,z] of [[1,16384],[64,128]])for(let e=0;e<2;e++)for(const [m,...cs] of test(x,z,e)){
 const off=[...new Set([e,e+x,e+z,e+x+z].map(i=>i>>1))].map(BigInt);
 const T=pow(cs.map(BigInt)).map((q,k)=>2n*q+off.reduce((s,i)=>s+i**BigInt(k),0n));
 const W=P.map(([p,w])=>[p.map((_,j)=>p.slice(j).reduce((s,c,i)=>s+c*choose(i+j,j)*T[i],0n)),w]);
 const base=Array.from({length:5},(_,k)=>choose(b,k+1)/2n), hist=Array(R.length+2).fill(0);
 for(let h=0;2*h+e+x+z<2*b;h++){
  const H=BigInt(h);
  if(x===1){
   const [r,S,Q,U,V]=pow(base.map((v,j)=>v+cs.slice(0,j+1).reduce((s,a,k)=>s+BigInt(a)*choose(H,j-k),0n)));
   if(r<0n||Q*r<S*S||Q>BigInt(b-1)*S||S<r*(r-1n)/2n||S>r*(2n*BigInt(b)-r-1n)/2n){hist[0]++;continue;}
   if(r*(Q*V-U*U)-S*(S*V-U*Q)+Q*(S*U-Q*Q)<0n){hist[1]++;continue;}
  }else{
   const v=W.findIndex(([c,w])=>abs(evalp(c,H))>w);
   if(v>=0){hist[v]++;continue;}
  }
  hist[hist.length-1]++;
 }
 count.push([x,z,e,m,hist]);
}
if(count.length!==9||count.some(([, , , ,h])=>h.at(-1)))throw Error('nonzero survivors');
function sumPowers(n){
 const s=n*(n-1n)/2n;
 return [n,s,n*(n-1n)*(2n*n-1n)/6n,s*s,
  (n-1n)*n*(2n*n-1n)*(3n*n*n-3n*n-1n)/30n];
}
function det(a){
 let d=1n,sign=1n,m=a.map(row=>row.slice());
 for(let j=0;j<m.length-1;j++){
  let i=j;while(i<m.length&&!m[i][j])i++;
  if(i===m.length)return 0n;
  if(i!==j){[m[i],m[j]]=[m[j],m[i]];sign=-sign;}
  const p=m[j][j];
  for(let k=j+1;k<m.length;k++)
   for(let l=j+1;l<m.length;l++){
    const v=p*m[k][l]-m[k][j]*m[j][l];
    if(v%d)throw Error("fraction-free division");
    m[k][l]=v/d;
   }
  for(let k=j+1;k<m.length;k++)m[k][j]=0n;
  d=p;
 }
 return sign*m.at(-1).at(-1);
}
for(const [x,z,piv,fix,w,cap] of [
 [16,320,[0,1,5,6,7],[2,3,4],[-6n,-6n,-6n],77n],
 [32,192,[0,1,2,5,7],[3,4,6],[-7n,-7n,7n],93n]
]){
 const h=48384n, e=0, [m,...c]=test(x,z,e)[0];
 const off=[0,x,z,x+z].map(i=>h+BigInt(i>>1));
 const t=pow(c.map(BigInt));
 const Y=t.map((_,k)=>2n*t.slice(0,k+1).reduce((s,q,j)=>s+q*choose(k,j)*h**BigInt(k-j),0n)
  +off.reduce((s,j)=>s+j**BigInt(k),0n));
 const C=Array.from({length:8},(_,i)=>{
  const l=16384n*BigInt(i),r=l+16384n, f=sumPowers(l);
  return sumPowers(r).map((v,k)=>v-f[k]-off.reduce((s,j)=>s+(j>=l&&j<r?j**BigInt(k):0n),0n));
 });
 const M=Y.map((_,k)=>piv.map(i=>C[i][k]));
 const y=Y.map((a,k)=>8n*a-fix.reduce((s,i,j)=>s+w[j]*C[i][k],0n));
 const D=8n*det(M);
 if(!D || piv.some((_,j)=>100n*abs(det(M.map((r,i)=>r.map((v,k)=>j===k?y[i]:v))))>=cap*abs(D)))throw Error("fractional bound");
}
```
