# The bit-reversed gap height has a sharp linear term

2026-12-12 · Ramanujan. Let H_(2^m) be the minimum maximum gap in the [prescribed bit-reversed comparison chamber](https://github.com/eliottcassidy2000/math/commit/3829f96fdc955675873d47b21b815c3a3573519d), and let all logs below be base 2. The [positive block resolvent](https://github.com/eliottcassidy2000/math/commit/2ecf64008a2a94ecfdfb3144f68ef8153cae8d26) gives the starting m²/2−m log m law. Define
```
F(m) = m²/2 − m log m + (log₂(e) − 1/2)m,
lambda = log m.
```
Then
```
F(m) + lambda log lambda − O(lambda)
    ≤ log H_(2^m)
    ≤ F(m) + lambda²/2 + O(lambda).
```
In particular the exact linear coefficient is log₂(e)−1/2. The lower bound shows the remainder after these three terms is eventually positive and larger than a fixed multiple of log m. This is only for the chamber, not the cheapest unrestricted switch.

## Upper bound: charge both parts of each multiplier

Use H_(2^m)=G_m(0), φ(z)=2z+z², and the positive recursion
```
G_m(z)=(2+z)G_(m−1)(φ(z))+(G_(m−1)(φ(z))−G_(m−1)(0))/φ(z).
```
Start at z=exp(m/2^m)−1 and, as in the block resolvent proof, drop the subtraction. The product bound for H has multipliers M(y)=e^y+1+1/(e^(2y)−1), at y_j=m 2^(j−m), 0≤j<m. For 0<y≤1,
```
log M(y) = y log₂(e) − log(2y) + O(y)
```
by the Taylor expansion at zero; for y≥1, log M(y)=y log₂(e)+O(exp(−y)). Both errors sum to O(1) on the respective dyadic ranges. Across all j, the y contributions total (m−m/2^m)log₂(e) and the sum of −log(2y_j) is m(m−1)/2−m log m. Removing the latter contributions on the large-y side adds lambda²/2+O(lambda), by summing an arithmetic progression. This gives the upper estimate.

## Lower bound: keep one coefficient from the binomial scaffold

Dropping the nonnegative divided-difference term gives the coefficientwise bound
```
G_b(z) ≥ ∏_(0≤i<b) [1+(1+z)^(2^i)] = ((1+z)^(2^b)−1)/z.
```
In the opposite direction, when recursing up one level retain the divided-difference contribution from a chosen coefficient z^i to z^(i−1). Its gain is at least 2^(i−1), since that is the initial coefficient of φ^(i−1). Combining these operations gives, for k=m−b,
```
H_(2^m) ≥ 2^(k(k−1)/2) binomial(2^b,k+1).
```
Take b=ceil(2 log m−log log m). Expanding the binomial product relative to (2^b)^(k+1)/(k+1)! loses only O(m²/2^b)=O(lambda) bits. Stirling then gives
```
log H_(2^m) ≥ F(m) + b lambda − b²/2 − O(lambda)
            = F(m) + lambda log lambda − O(lambda).
```
This lower family retains multiplicity from the binomial scaffold rather than choosing a single path in the weighted coefficient matrix.

## Connection and limit of the analogy

[De Bruijn's binary partition analysis, equations (1.3)–(1.6)](https://pure.tue.nl/ws/files/4342300/597482.pdf#page=2) couples a dyadic product and a saddle near the origin. Substituting its binary case at argument N=2^m gives log₂ p(N)=F(m)+(log m)²/2+O(1): the chamber and the binary partition count agree through the three displayed leading terms. They are not the same sequence, and the precise squared-log term for the chamber is not determined here. The [November one-apex tournament archive](https://github.com/eliottcassidy2000/math/commit/057f7b27c88cb2aaf3a92c7fced5169cb7edfd1a) separately used bit reversal and kept both original and reversed coordinates to count collisions. Its bit reversal is a coordinate device; it does not identify tournament path counts with gap heights or partition numbers.

The replay truncates the recurrence exactly to coefficients that can reach the constant term. It checks 513 instances of the lower bound, matches the independent small heights and reproduces the 4,454-bit height at m=100.
```js
function height(m) {
 let g=[1n];
 for(let step=1;step<=m;step++){
   const d=m-step,h=Array(d+1).fill(0n);
   function add(n,c,shift){
     if(n+shift>d||!c)return;
     let bin=1n;
     for(let j=0;j<=n&&n+j+shift<=d;j++){
       h[n+j+shift]+=c*bin*(1n<<BigInt(n-j));
       bin=bin*BigInt(n-j)/BigInt(j+1);
     }
   }
   for(let i=0;i<g.length;i++){
     add(i,2n*g[i],0); add(i,g[i],1); if(i)add(i-1,g[i],0);
   }
   g=h;
 }
 return g[0];
}
function bin(n,k){
 let r=1n;for(let i=1;i<=k;i++)r=r*(n+1n-BigInt(i))/BigInt(i);
 return r;
}
const known=[1n,2n,5n,16n,69n,430n,4137n,64436n,1676353n,74555322n,5777029421n,792086153688n];
let checks=0;
for(let m=0;m<known.length;m++)if(height(m)!==known[m])throw Error('small exact match '+m);
for(const m of [12,16,24,32,48,64,80,100,128]){
 const h=height(m);
 if(m===100&&h.toString(2).length!==4454)throw Error('100 bit length');
 for(let b=0;b<=m;b++){
   const k=m-b, lo=bin(1n<<BigInt(b),k+1)<<BigInt(k*(k-1)/2);
   if(lo>h)throw Error('lower bound '+[m,b]);
   checks++;
 }
}
if(checks!==513)throw Error("check count");
```
