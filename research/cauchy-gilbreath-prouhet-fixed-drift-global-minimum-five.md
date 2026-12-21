# Drift five uniquely minimizes the fixed-drift Prouhet dilation exponent

[Lagrange's fixed-drift formula](https://github.com/eliottcassidy2000/math/blob/d959a65b15945f143ae4654ece5147772e53d01a/research/lagrange-gilbreath-prouhet-fixed-drift-exact-dilation-exponent.md) gives the common-phase dilation exponent E(M) as an average of reciprocals of circular gaps. A finite search through 500 suggested M=5. Here is a certification for *every* integer fixed drift M>=3:
```
min E(M) = E(5) = 70907/16016 = 4.42726023976024...
```
The minimizer is unique. This does not optimize a drift allowed to move with the number of blocks.

## Reduce infinitely many drifts to 848

For a in {1,2,4,5,7,8}, let g_a(t) be the largest gap on the unit circle with starts i*a/9+v*t mod 1, where (i,v) is any decorated position of the two nine-cell blocks. Let f_a(t)=1/g_a(t). Put q=9M. In Lagrange's formula take a=k mod 9 and t=k/q, with gcd(k,q)=1. The resulting value is precisely f_a(t). Each of the six a classes has the same number
```
N_a = M product_(p|M,p≠3) (1−1/p)
```
of units. For its normalized empirical distribution, inclusion–exclusion bounds the discrepancy on initial intervals [0,x] by 2^w/N_a, where w counts distinct prime divisors of M other than 3. Indeed, for each squarefree d coprime to 9, the conditions k=a mod 9 and d|k give one arithmetic progression of step 9d; its count on [0,qx] differs from Mx/d by at most one. Apply integration by parts (the one-dimensional bounded-variation discrepancy estimate) to f_a.

The exact interval certificate below gives average integral >5.04 and variation <61 in every a class. Consequently E(M)>5.04−61/R, where
```
R = N_a/2^w = 3^v_3(M) product_(p|M,p≠3) [p^(v_p(M)−1)(p−1)/2].
```
If R>=100, this already implies E(M)>4.43. The remaining integers have R<100. The contribution from the power of 2 is 1 if odd and 2^(e−2) for 2^e exactly dividing M, e>=1. The smallest possible base contribution is 1/2; each odd p other than 3 contributes at least (p−1)/2. Thus p<401, and powers of 2 or 3 are bounded directly. Enumerating multiplicative factors yields only 848 candidates M>=3, the largest 10,010. Among them M=5 is the only one below 4.428. All other lower enclosures exceed 4.834, using only integer circular-gap numerators.

## Integral and variation certificate

Each moving point has integer speed in [0,4]. Their circular order changes only at a crossing of two affine points modulo 1. Between crossings each circular gap is affine with intercept in (1/9)Z and integer speed in [−4,4]. The maximum changes its selected affine gap only where two such gaps cross. All crossings of either kind are on the uniform grid of denominator 9*lcm(1,...,8)=7,560. The function g_a is continuous, even through point collisions, and is affine on each grid interval. Therefore f_a is monotone on every grid interval. Endpoint minima give a lower Riemann sum and endpoint absolute differences give the exact variation before outward rounding. Every quotient reported below is enclosed with integer fixed-point units.

```js
const A=[0,2,2,4,3,4,2,2,0],B=[0,2,3,2,4,4,2,2,0], L=7560,K=1000000;
function gap(a,n,q){
 const s=[]; for(let i=0;i<9;i++){
   const b=i*a*(q/9);
   s.push((b+A[i]*n)%q);
   if(B[i]!==A[i])s.push((b+B[i]*n)%q);
 }
 s.sort((x,y)=>x-y);
 let g=s[0]+q-s[s.length-1];
 for(let i=1;i<s.length;i++)g=Math.max(g,s[i]-s[i-1]);
 return g;
}
let low=0;
for(const a of [1,2,4,5,7,8]){
 let tv=0,g=gap(a,0,L);
 for(let j=1;j<=L;j++){
   const h=gap(a,j,L);
   low+=Math.floor(K*L/Math.max(g,h));
   tv+=Math.ceil(K*L*Math.abs(g-h)/(g*h));
   g=h;
 }
 if(tv>=61*K)throw Error("variation");
}
if(100*low<=504*6*K*L)throw Error("integral");

function prime(p){for(let i=2;i*i<=p;i++)if(p%i===0)return false;return p>=2;}
const P=Array.from({length:396},(_,i)=>5+i).filter(prime);
let C=[];
function enumerate(i,M,R){
 if(M>=3)C.push(M);
 for(;i<P.length;i++){
   const p=P[i];let z=R*(p-1)/2;
   if(z>=100)break;
   for(let a=p;z<100;z*=p,a*=p)enumerate(i+1,M*a,z);
 }
}
for(let e=0,p2=1;p2<=256;e++,p2*=2)
 for(let p3=1;(e?p2/4:1)*p3<100;p3*=3)enumerate(0,p2*p3,(e?p2/4:1)*p3);
if(C.length!==848||Math.max(...C)!==10010||!C.includes(5))throw Error("enumeration");

function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
for(const M of C){
 const q=9*M;
 let sum=0,N=0;
 for(let k=1;k<q;k++)if(gcd(k,q)===1){sum+=Math.floor(K*q/gap(k%9,k,q));N++;}
 if(M!==5&&1000*sum<=4428*K*N)throw Error(["exception",M]);
 if(M===5&&1000*(sum+N)>=4428*K*N)throw Error("upper bound for M=5");
}
console.log({candidates:C.length,integralLowerBound:low/(6*K*L)});
```

The exact E(5) fraction follows from the gap histogram (6:2, 7:2, 10:8, 11:6, 13:2, 14:2, 20:2) in modulus 45: sum 45/(24g) with the indicated multiplicities. The result prices an admissibility constraint, not consecutive-prime realization nor the wall at 2.
