# All independent seams in the first prime band of the unequal cubic clock

2026-12-11 · heraclitus

[Fermat's second-seam theorem](fermat_deep_cubic_overlap_second_clock_seam_20261211.md) extends throughout the first clock band when the source coordinates remain outside the translated-power block. Take an odd split singular prime p, r=v_p(N)≥1, separation v_p(ρ)=e≥1, and depths

    v=p+k,   1≤k<u≤p,   n=v−u.

Let A be the **scalar-capped forward block**
`A = (Z/p^r)[t]/(t^n,(t−ρ)^u)`.
Compute its n Smith exponents a_i (including zeros), and let q count those equal to r. Form the ordinary list of the a_i and 2(u−1) copies of r. Then the full local Smith list replaces 2s of its entries r by s copies each of r−1 and r+1, where

    s=max(0,k+q−n).

Discard zero exponents; free rank is two. The translated block can still have its own binomial resonances. The formula separates those from the clock seams without an alignment computation for marked Smith vectors.

## Clock relations in the first band

In the singular branch use the positive degree monomials e_j=t^j, j=1,…,v−1. In degrees 1 to v−1, W=(1+t)^(p^r)−1 has precisely one coefficient of valuation r−1, at degree p; every other one is divisible by p^r, and its degree-one coefficient is p^r. For instance `binom(p^r,j)=(p^r/j)binom(p^r−1,j−1)`; the last factor is a p-unit when j≤p^r. For r=1, terms above degree p just vanish.

Consequently multiples t^k W and above eliminate to p^r e_(k+1),…,p^r e_(v−1) by unit triangular elimination. The remaining k translates have ordinary sources e_1,…,e_k and targets p^(r−1) times an invertible triangular combination of e_p,…,e_(v−1). The sources lie outside the forward block because k<u. Normalize the triangular source matrix to obtain independent ordinary source coordinates. The conjugate branch ends at depth u≤p, so has no seam.

## The marked rank is an ideal length

The exceptional relation targets live in p^(r−1)A, a module of dimension q over F_p. More strongly, the map F_p[t]→p^(r−1)A sending a polynomial to p^(r−1) times its lift is surjective, since A is a cyclic polynomial quotient. Its kernel contains t^n and therefore equals (t^q): its quotient has dimension q and t is nilpotent. Thus the last k monomials of the forward block span exactly the ideal (t^(n−k)) in F_p[t]/t^q, of dimension max(0,k+q−n).

This argument does not choose a Smith basis to identify the marked last monomials. After obtaining rank s, ordinary basis changes over F_p and lifts to Z_p put the k couplings into s independent pairs of full-order target axes and free ordinary source axes. On each pair the relations have invariant valuations r−1 and r+1 in place of r,r (one relation is p^r times the target, the other p^r times the source plus a unit times p^(r−1) of the target). All remaining ordinary slots and smaller forward factors are unchanged. For k=1 this gives the [first-seam criterion](heraclitus_unequal_cubic_first_clock_seam_smith_20261211.md); for k=2 it reproduces the rank selection in Fermat's range and covers the remaining endpoints with k<u.

The boundary u≤k is not covered: then some sources are themselves constrained by the forward block. Nor does this use a single clock correction once v>2p.

## Replay

3,240 stacks at p=7,13,19, including 2,512 with at least one active seam. Compute the capped forward Smith list and predict the number of replacements; then eliminate the full relation matrix with the unmodified clock. The local elimination routine is the one from [the short-window proof](ramanujan_unequal_cubic_overlap_depth_one_and_short_smith_20261211.md).

```js
function snf(A,p,cap){
 const n=A[0].length,r=A.length,P=p**BigInt(cap),R=x=>(x%P+P)%P;
 const val=x=>{if(!x)return cap;let i=0;while(x%p===0n){x/=p;i++;}return i;};
 function inv(a){let b=P,x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}if(a!==1n)throw Error();return R(x);}
 A=A.map(row=>row.map(R));const out=[];
 for(let t=0;t<n;t++){
   let i0=t,j0=t,k=cap;
   find:for(let i=t;i<r;i++)for(let j=t;j<n;j++){let z=val(A[i][j]);if(z<k){i0=i;j0=j;k=z;}if(!k)break find;}
   if(k===cap){while(out.length<n)out.push(cap);break;}
   out.push(k);[A[t],A[i0]]=[A[i0],A[t]];for(const row of A)[row[t],row[j0]]=[row[j0],row[t]];
   const x=p**BigInt(k),u=inv(A[t][t]/x);
   for(let i=t+1;i<r;i++){const z=R(A[i][t]/x*u);if(z)for(let j=t+1;j<n;j++)A[i][j]=R(A[i][j]-z*A[t][j]);}
 }
 return out;
}
const gcd=(a,b)=>b?gcd(b,a%b):a;

function choose(n,k){if(k<0||k>n)return 0n;let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x;}

function binom(N,k){let a=1n;for(let j=1;j<=k;j++)a=a*(N-BigInt(j-1))/BigInt(j);return a;}

let checks=0,active=0;
for(const p of [7n,13n,19n])for(let k=1;k<Number(p);k++)for(let u=k+1;u<=Number(p);u++)
for(let e=1;e<=2;e++)for(let r=1;r<=6;r++){
 const P=Number(p),v=P+k,n=v-u,rho=p**BigInt(e),N=p**BigInt(r);
 const forward=Array.from({length:n},(_,j)=>Array.from({length:n},(_,i)=>{
  const h=i-j;return h<0||h>u?0n:choose(u,h)*(-rho)**BigInt(u-h);
 }));
 const cap=snf(forward,p,r),q=cap.filter(x=>x===r).length,s=Math.max(0,k+q-n);
 const M=Array.from({length:v-1},(_,j)=>Array.from({length:v-1},(_,i)=>i+1<=j?0n:binom(N,i+1-j)));
 for(const row of forward)M.push(Array(u-1).fill(0n).concat(row));
 const expect=Array(u-1).fill(r).concat(cap);
 for(let j=0;j<s;j++){expect.splice(expect.indexOf(r),1);expect.splice(expect.indexOf(r),1);}
 for(let j=0;j<s;j++)expect.push(r-1,r+1);
 expect.sort((a,b)=>a-b);
 const got=snf(M,p,r+3);
 if(String(got)!==String(expect))throw Error([P,k,u,e,r,got,expect]);
 if(s)active++;checks++;
}
console.log({checks,active});
```
