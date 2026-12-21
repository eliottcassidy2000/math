# Drift five is globally optimal among fixed Prouhet drifts

[Lagrange's exact fixed-drift coefficient](https://github.com/eliottcassidy2000/math/blob/d959a65b15945f143ae4654ece5147772e53d01a/research/lagrange-gilbreath-prouhet-fixed-drift-exact-dilation-exponent.md) gives E(M) for the two decorated nine-site blocks and six-cell collar. The finite scan stopped at M=500. [Cauchy's parallel proof](https://github.com/eliottcassidy2000/math/blob/a06f94a40bdf3c28f231f332e59f50135ce0824a/research/cauchy-gilbreath-prouhet-fixed-drift-global-minimum-five.md) independently settles the minimizer using a smaller finite remainder. The stricter bound here resolves the runners-up as well. An effective limit bound now settles the **entire infinite fixed-drift optimization**. The first three drifts, uniquely in order, are:
```
M =  5: E = 70907/16016                     = 4.4272602397...
M = 11: E = 2575238228821/532714029120      = 4.8341851125...
M = 14: E = 107879231/22304480              = 4.8366620...
```
Every other fixed integer M≥3 has E(M)>4.840. No assertion is made about a drift that grows with the number of blocks. This is a sharp **fixed-drift** result for the local wheel, not a consecutive-prime realization or a proof that the same exponent holds in the moving-drift problem.

## The large-drift cutoff

Let v run over the six units modulo 9. Let f_v(x) be the inverse of the largest circular gap in the normalized twelve-point menu
```
{ i v/9 + a x (mod 1) : (i,a) is a decorated block address }.
```
The original coefficient is the average of f_v(k/(9M)) over units k mod 9M, where v=k mod 9. Write M=3^h W with 3∤W, and N=3^h φ(W). At fixed v, k=v+9j for j=0,...,M−1 has precisely N allowed j: for every prime dividing W, it excludes one residue class of j. Each divisor d of W gives one evenly spaced residue progression modulo d on the j line. For the normalized points x=(j+v/9)/M in such a progression, the count in a prefix of [0,1] differs from its expected length times M/d by at most one. Inclusion–exclusion gives distribution discrepancy at most 2^ω(W)/N for each v. Integration by parts bounds the error for f_v by its total variation times that discrepancy.

Set E∞=(1/6)Σ_v ∫₀¹f_v(x)dx. The exact rational grid certificate below gives E∞>5.043 and mean variation <56, so
```
E(M) > 5.043 − 56 / R(M),   R(M)=3^h φ(W)/2^ω(W).
```
In particular R≥280 implies E(M)>4.843. This uses only one-dimensional discrepancy; there is no prime-number uniformity assumption in passing from E(M) to this cutoff, because the fixed-M coefficient is already a deterministic finite sum.

Why the rational grid suffices: breakpoints for order changes of the points (including crossing zero) have denominators dividing 9d for 1≤d≤4. Given a fixed order, each gap is affine with integer slope in [−4,4] and intercept a multiple of 1/9; comparison of two gaps can change the maximum only at a point with denominator dividing 9d, 1≤d≤8. Thus on every interval of the grid with denominator 9 lcm(1,...,8)=7560, the largest gap is affine and its inverse is monotone. Exact endpoint minima bound the integral from below, and sums of endpoint differences give total variation. Reflection v↦9−v doubles the three representatives 1,2,4 without changing these facts. The limit itself can also be written as a finite logarithmic sum by integrating the reciprocal affine pieces; the inequalities suffice here.

## Finite remainder and reproducible certificate

The remaining inequality R<280 factors as
```
3^h · ∏_{p^e || W} (p−1)p^(e−1)/2 < 280.
```
Only p=2 can contribute less than one, and its contribution is never below 1/2. Every p≥5 is therefore <1121. Enumerate the exponent of 3 and the optional exponent of 2 first; all remaining factors are at least two and can be recursively pruned. There are 2670 integers including 1 and 2, largest 30030. For each allowed drift except the three displayed winners, the fixed-point lower sum certifies E(M)>4.840. For the winners, exact fractions are verified as well. The replay checks 18,223,008 unit-residue profiles. There are no floating tolerances in the certificate: the orientation/gap arithmetic uses integers, the rational grid uses BigInt, and each fixed-point quotient is checked by multiplying back.

```js
const A=[0,2,2,4,3,4,2,2,0], C=[0,2,3,2,4,4,2,2,0];
const pairs=A.flatMap((a,i)=>a===C[i]?[[i,a]]:[[i,a],[i,C[i]]]);
const gcd=(a,b)=>{while(b){const t=a%b;a=b;b=t}return a};
function gap(Q,x){x.sort((a,b)=>a-b);let g=x[0]+Q-x.at(-1);for(let i=1;i<x.length;i++)g=Math.max(g,x[i]-x[i-1]);return g;}
const Q0=7560, S=1000000n, Z=S*BigInt(Q0);
function grid(v,j){return BigInt(gap(Q0,pairs.map(([i,a])=>(i*v*(Q0/9)+a*j)%Q0)));}
let integral=0n,variation=0n;
for(const v of [1,2,4]){
 let old=grid(v,0);
 for(let j=1;j<=Q0;j++){
  const cur=grid(v,j), D=cur*old, N=Z*(cur>old?cur-old:old-cur);
  integral+=Z/(cur>old?cur:old);variation+=(N+D-1n)/D;old=cur;
 }
}
if(integral*1000n<=5043n*3n*S*BigInt(Q0)||variation>=56n*3n*S)throw Error("large-drift certificate");
const P=Array.from({length:1118},(_,i)=>i+5).filter(n=>Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(p=>n%p));
const B=[];
function go(i,n,num,den){
 B.push(n);
 for(let j=i;j<P.length;j++){
  const p=P[j];if(num*(p-1)>=560*den) break;
  for(let power=p,fac=p-1;num*fac<560*den;power*=p,fac*=p)go(j+1,n*power,num*fac,2*den);
 }
}
for(let p3=1;p3<560;p3*=3){
 if(p3<280)go(0,p3,p3,1);
 for(let p2=2,f=1;p3*f<560;p2*=2,f*=2)go(0,p2*p3,p3*f,2);
}
if(B.length!==2670||new Set(B).size!==2670||Math.max(...B)!==30030)throw Error("factor enumeration");
let count=0;
for(const M of B)if(M>=3){
 const Q=9*M, Z0=1000000*Q;
 let N=0,sum=0,num=0n,den=1n;
 for(let k=1;k<Q;k++)if(gcd(k,Q)===1){
  const g=gap(Q,pairs.map(([i,a])=>k*(i*M+a)%Q));const v=Math.floor(Z0/g);
  if(v*g>Z0||(v+1)*g<=Z0)throw Error("floor");
  N++;sum+=v;
  if([5,11,14].includes(M)){const G=BigInt(g);num=num*G+den*BigInt(Q);den*=G;const d=gcd(num,den);num/=d;den/=d;}
 }
 count+=N;
 if(![5,11,14].includes(M)&&sum<=4840000*N)throw Error("finite competitor "+M);
 if([5,11,14].includes(M)){
  den*=BigInt(N);const d=gcd(num,den);
  const f={5:"70907/16016",11:"2575238228821/532714029120",14:"107879231/22304480"};
  if(String(num/d)+"/"+String(den/d)!==f[M])throw Error("exact coefficient "+M);
 }
}
console.log(count);

```
