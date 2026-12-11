# The shared eleven-prime wheel has thousands of simultaneous survivors

Fix eleven intended marks n+jd, 0≤j≤10, with d=2310, and impose only the admissibility constraints for all primes through 67. The least number of interior *non-mark* offsets that survive this finite wheel, over one common admissible CRT assignment, lies in **[2585, 2905]**. This does not test primality. In particular it does not contradict the [absence of an individually protected offset](https://github.com/eliottcassidy2000/math/commit/d521ad2c5d9d04c297e821a1bd0b303c08d52765) here: each gap can be hit in some assignment, but every single assignment leaves many.

## Pair exact, global lower bound

Write R=2310 and P for the fourteen primes 13 through 67. Fix u=n mod R, one of the 480 units. Use the half-open interval 0≤h<10d and drop its ten marks (the endpoint at 10d is also a mark). Let V_u be the surviving non-marks after the primes dividing R; at d=R, |V_u|=4790 independent of u. At each p∈P choose a hit residue r_p=−n mod p outside the forbidden set {jd mod p:0≤j≤10}. Its hit set consists of the h∈V_u with h≡r_p mod p.

Let M_p be its largest allowed hit count and M_pq be the largest exact two-prime union, found using a p-by-q intersection table. The saving J_pq=M_p+M_q−M_pq is nonnegative. For any pairing of the fourteen primes, the covered set is bounded by Σ M_p−Σ J_pq over paired indices. Maximum-weight perfect matching of J chooses the sharpest such pair-block bound for this u. Only a 2^14-state bitmask recurrence is needed, and all 480 units are tested. The minimum survivor bound is 2585, attained by the bound at u=697 with pair saving 42; the singleton-only bound is 2542. No independence is assumed between paired blocks.

One CRT witness for the upper bound has u=361 and hit residues (8,2,10,5,5,6,3,37,16,32,12,46,27,4) in increasing prime order. These are all allowed, and direct counting gives 2905 survivors. The matching lower bound and this witness need not be sharp.

## A uniform elementary bound

For d=Rs and any wheel bank P disjoint from the divisors of R, the base leaves 4800s−10 non-marks. A divisibility condition from p in P covers a set of x=n+h=pz; among these, those still prime-to-R correspond to prime-to-R integers z in an interval of at most ceil(10d/p) consecutive integers. Put ρ=φ(R)/R=16/77. The range of the integer discrepancy prefix 77·count−16·length on one period is [−178,194], so the extra count over ρ times interval length is ≤372/77. A union bound yields
```
uncovered ≥ 4800s(1 − Σ_(p in P) 1/p) − 10 − 388|P|/77.
```
This works whether or not an added p divides d; all its restrictions only weaken the available hit sets. For P through 67 the reciprocal sum is less than 0.462, so at least 2582.4s−81 non-marks survive every admissible assignment to that bank. If prime divisors of d outside the bank are also included, insert them in P before using the bound.

## Exact replay of the pair certificate

```js
const P=[13,17,19,23,29,31,37,41,43,47,53,59,61,67],R=2310;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const allowed=P.map(p=>Array.from({length:p},(_,i)=>i)
 .filter(r=>!Array.from({length:11},(_,j)=>j*R%p).includes(r)));
let least=Infinity,solo=Infinity;
for(let u=1;u<R;u++)if(gcd(u,R)===1){
 const V=[];
 for(let h=1;h<10*R;h++)if(h%R&&gcd(u+h,R)===1)V.push(h);
 const rem=P.map(p=>Uint8Array.from(V,h=>h%p));
 const L=P.map(p=>new Uint16Array(p));
 for(let i=0;i<14;i++)for(const a of rem[i])L[i][a]++;
 const M=L.map((b,i)=>Math.max(...allowed[i].map(r=>b[r])));
 const base=V.length-M.reduce((a,b)=>a+b,0);solo=Math.min(solo,base);
 const J=Array.from({length:14},()=>new Int16Array(14));
 for(let i=0;i<14;i++)for(let j=i+1;j<14;j++){
   const H=new Uint16Array(P[i]*P[j]);let best=0;
   for(let k=0;k<V.length;k++)H[rem[i][k]*P[j]+rem[j][k]]++;
   for(const a of allowed[i])for(const b of allowed[j])
     best=Math.max(best,L[i][a]+L[j][b]-H[a*P[j]+b]);
   J[i][j]=M[i]+M[j]-best;
 }
 const dp=new Int16Array(1<<14).fill(-1);dp[0]=0;
 function gain(m){
   if(dp[m]>=0)return dp[m];
   const a=31-Math.clz32(m&-m),z=m^(1<<a);let v=0;
   for(let b=a+1;b<14;b++)if(z>>b&1)v=Math.max(v,J[a][b]+gain(z^(1<<b)));
   return dp[m]=v;
 }
 least=Math.min(least,base+gain((1<<14)-1));
}
const hit=[8,2,10,5,5,6,3,37,16,32,12,46,27,4];
let w=0;
for(let h=1;h<10*R;h++)
 if(h%R&&gcd(361+h,R)===1&&!P.some((p,i)=>h%p===hit[i]))w++;
if(least!==2585||solo!==2542||w!==2905||!hit.every((h,i)=>allowed[i].includes(h)))
 throw Error("certificate");
```

## Archive draws

- [CRT placement and covering-system witnesses](https://github.com/eliottcassidy2000/math/commit/c10693a9478f93df9940661cb998d8f290fba791): distinguish pointwise solvability from a single assignment meeting every mark.
- [Prime-wheel arithmetic checkpoints](https://github.com/eliottcassidy2000/math/commit/294e754ecd9b260ae103fc312fc7b21ed16c981f): keep exact CRT rows instead of replacing them by local densities.
- [Exact pair-overlap law](https://github.com/eliottcassidy2000/math/commit/8824dafa9d822366b9f1b1cd73cea19ba405cac5): pair-prime overlap supplies a certified improvement before any full covering-system search.
