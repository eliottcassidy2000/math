# The next Witt high strips with original slot ceilings

Extends [Euler's uncapped two-strip count](https://github.com/eliottcassidy2000/absolute-shtuka/blob/70a6e4eef75e9e184a456c744d477aed3a0702f1/sources/witt-three-sector-second-high-window-exact-dimension.md). Work in the actual depth-three local valuations, with p odd, 2≤e_X,e_Y,e_S<p, homogeneous integral degree D, and original slot caps C_X,C_Y in weights 1,p,p². Take near-maximal cut in **either original slot**, not in the shear (we choose X). Put δ=e_X D−h_X and suppose 0≤δ<min(p²,(e_X+1)p). The result keeps both caps. It reduces the regime before the first spectator digit to a closed formula, and the first strip with a spectator digit to one explicit small jet matrix.

Write x=X₀, y=Y₀, A=X₁, B=Y₁, u=x−y. For the high X sector, relative to e_X times degree the costs are 0 for x, e_X for y, p for A, e_X p for B, and at least p² for every second-digit or raised-order basis term (by the [one-sector valuation basis](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8383e2be21273facf92cdd0b1a78efcfe56d2db1/sources/heraclitus-original-witt-depth-three-local-normal-form.md)). Thus the only possible tail types are A^a for 0≤a≤floor(δ/p), and B if δ≥e_X p. No A B or B² survives in the stated range and a<p, so there is no hidden change of basis involving A^(2p). Write the corresponding coefficients as P_a and Q.

For each component A^aB^b with b=0 or (a,b)=(0,1), let N=D−p(a+b), and dehomogenize its coefficient by y=1, z=x/y. Its allowable monomial interval, after both opposed sectors and both slot ceilings, is precisely

    L=max(0, ceil((h_X−a(e_X−1)p)/e_X), N−C_Y+pb),
    U=min(N, C_X−pa, N−max(0,ceil((h_Y−b(e_Y−1)p)/e_Y))).

An empty interval has dimension zero. This is a support condition, not a bound on a cancellation: the first two sectors are separately monomial on the first digits, and the caps act independently on each displayed tail type.

## Closed formula before the spectator tail

Set m=ceil(h_S/e_S). If Q is absent, every P_a must vanish to order m at z=1, independently. The dimension is Σ_a max(0,U_a−L_a+1−m). This extends the uncapped two-strip theorem to up to e_X independent strips and keeps the original caps exactly. Indeed in the shear, A is the sum of the new collapsing first tail W, the spectator B, and the genuine carry C. The first-digit shear valuation is monomial in W,B. Read the coefficient of the highest B power first; subtract that already-valid component, and descend. Multiplication by z^L is a unit near z=1, so the first m jets on a consecutive exponent interval have rank min(m,length) in any characteristic.

## At the first spectator tail there is one coupling

Write C(z)=((z−1)^p+1−z^p)/p over the integers, then reduce mod p. Let n=max(0,ceil((h_S−(e_S−1)p)/e_S)). All P_a with a≥2 still contribute independently, as above: peel them by decreasing B-degree. For the coupled part P₀+A P₁+B Q, the exact tests are

    P₀+C P₁ ≡0 mod (z−1)^m,
    P₁+Q    ≡0 mod (z−1)^m,
    P₁      ≡0 mod (z−1)^n.

The third report is the collapsing tail W. The head and B tests are the first two reports. Their leading symbols in the shear are independent, so tracking just P₁+Q misses an actual constraint. There is no division by a zero-width interval. Put J_j(f) equal to the first j Taylor coefficients at 1. Form columns from the allowed exponent intervals:

    P₀ at exponent k : (J_m(z^k),     0,           0)
    P₁ at exponent k : (J_m(C z^k),   J_m(z^k),    J_n(z^k))
    Q  at exponent k : (0,            J_m(z^k),    0).

The coupled dimension is its number of columns minus its exact rank over the prime field. Entries are binomial coefficients mod p and the known first Witt carry. This is a finite formula at arbitrary D and caps, but it does not turn the chart with a *high shear cut* into a capped independent-slot chart. The carry cannot be replaced in the equations simply because some rank examples agree. If the P₀ interval length is at least m, its jet map is onto and the carry only changes the chosen lift, not the dimension.

At p=5 and e_X=e_Y=e_S=2, D=12, cuts (13,2,2), the uncapped count is 7. Caps (10,8) leave 5, and caps (9,8) leave 3. This is beyond Euler's strict deficit-<2p strip. The P₁ and Q coupling descends directly from the Witt carry, rather than treating the two higher-coordinate reports independently.

### Independent matrix checks on the third strip e_X=2

The direct test expands powers of (W+B+C) and reads every prohibited coefficient in the shear; it does not use the preceding triangular elimination. It agrees with the compressed test in 3,200 deterministic sampled cases of odd primes 3,5,7,11, including different exponents and caps. This is a verification of the finite replay, not the proof of the formula. No new Lean build is claimed.

```js

const mod=(x,p)=>(x%p+p)%p;
function inv(x,p){for(let i=1;i<p;i++)if((x*i)%p===1)return i;throw Error("not invertible");}
function small(a,b,p){if(b<0||b>a)return 0;let r=1;for(let i=1;i<=b;i++)r=mod(r*(a+1-i)*inv(i,p),p);return r;}
function bin(a,b,p){if(b<0||b>a)return 0;let r=1;while(a||b){r=mod(r*small(a%p,b%p,p),p);a=Math.floor(a/p);b=Math.floor(b/p);}return r;}
function rank(M,p){let P=[];let r=0;for(let A of M){let a=A.slice();for(let j=0;j<a.length;j++)if(a[j]){if(P[j]){let c=a[j];for(let i=j;i<a.length;i++)a[i]=mod(a[i]-c*P[j][i],p);}else{let c=inv(a[j],p);P[j]=a.map(b=>mod(b*c,p));r++;break;}}}return r;}
function columns(p,D,cx,cy,h,e,hs,f,hy){
 let data=[];
 for(const [a,b] of [[0,0],[1,0],[2,0],[0,1]]){
  let N=D-p*(a+b),L=Math.max(0,Math.ceil((h-p*a)/2),N-cy+p*b), R=Math.min(N,cx-p*a,N-Math.max(0,Math.ceil((hy-b*(e-1)*p)/e)));
  let list=[]; for(let j=L;j<=R;j++)list.push(j);data.push([a,b,N,list]); 
 }
 return data;
}
function raw(p,i){return i>0&&i<p?mod((i%2?-1:1)*inv(i,p),p):0} // C coeff at z=1 switches as -binom(p,i)/p
function reduced(p,D,cx,cy,h,e,hs,f,hy,on=true){
 const [head,A,S,Q]=columns(p,D,cx,cy,h,e,hs,f,hy);
 const m=Math.ceil(hs/f),n=Math.max(0,Math.ceil((hs-(f-1)*p)/f)),c=Array.from({length:m},(_,i)=>on?raw(p,i):0);
 function base(j){return Array.from({length:m},(_,i)=>bin(j,i,p));}
 let rows=[];
 for(let [k,x] of [[0,head],[1,A],[2,Q]])for(let j of x[3]){
   let a=base(j), b=Array(m).fill(0),d=Array(n).fill(0);
   if(k===0)rows.push([...a,...b,...d]);
   if(k===1)rows.push([...a.map((_,i)=>mod(c.slice(1,i+1).reduce((s,v,j)=>s+v*a[i-j-1],0),p)),...a,...a.slice(0,n)]);
   if(k===2)rows.push([...b,...a,...d]);
 }
 return rows.length-rank(rows,p)+Math.max(0,S[3].length-m);
}
function direct(p,D,cx,cy,h,e,hs,f,hy,on=true){
 let A=columns(p,D,cx,cy,h,e,hs,f,hy), indices=new Map, m=Math.ceil(hs/f), C=Array.from({length:m},(_,i)=>on?raw(p,i):0);
 const mul=(a,b)=>Array.from({length:m},(_,j)=>mod(a.slice(0,j+1).reduce((u,y,k)=>u+y*b[j-k],0),p));
 let rows=[];
 for(let [a,b,N,S] of A)for(let x of S){
  let J=Array.from({length:m},(_,j)=>bin(x,j,p));let R=new Map();
  for(let k=0;k<=a;k++)for(let l=0;k+l<=a;l++){
   let n=a-k-l,w=J;
   for(let j=0;j<n;j++)w=mul(w,C);
   let coeff=bin(a,k,p)*bin(a-k,l,p);
   for(let i=0;i<m&&f*i+k*(f-1)*p<hs;i++){
    let x=mod(coeff*w[i],p); if(!x)continue;
    let s=[k,b+l,i].join(':');
    if(!indices.has(s))indices.set(s,indices.size);
    R.set(indices.get(s),x);
   }
  }
  rows.push(R);
 }
 return rows.length-rank(rows.map(a=>Array.from({length:indices.size},(_,j)=>a.get(j)||0)),p);
}

let n=0;
for(let p of [3,5,7,11])for(let i=0;i<800;i++){
 const rand=m=>((Math.imul(i+n+1,3246513)^Math.imul(n+81,73189))>>>0)%m;
 const D=2*p+rand(6*p),h=2*D-2*p-rand(p),e=2+(p>3?rand(p-2):0),f=2+(p>3?rand(p-2):0),
       cx=D-rand(p*2),cy=D-rand(p*2),hy=rand(e*D+1),hs=rand(f*D+1);
 const I=[p,D,cx,cy,h,e,hs,f,hy];n++;
 if(reduced(...I)!==direct(...I))throw Error(I);
}
console.log(n);
```
