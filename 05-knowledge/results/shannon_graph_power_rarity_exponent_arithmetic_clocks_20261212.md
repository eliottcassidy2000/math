
# Reading Wieferich lifts and Fermat clocks in the graph-power decay exponent

For the [Eulerian graph power target law](https://github.com/eliottcassidy2000/math/commit/c3bc4693c066d83712ca4caab73e58102417a109), write θ(M)=1−α(M) for the decay exponent when the odd part of the power is M. This note works with that exponent at **fixed** M. It supplies an arithmetic decoder, including exact conditions for independent and maximally synchronized prime-factor clocks.

## Prime powers: the reduced exponent is a base-prime code

Write l for an odd prime, d=ord_l(2), v=v_l(2^d−1), and I=(l−1)/d. Then

    θ(l^a) = I Σ_(j=1)^a l^(−j−max(0,j−v)).

To see this and its composite extension, expand the reciprocal of gcd by divisor Möbius inversion. If w(D)=∏_(p|D)(1−p), with w(1)=1, then

    α(M) = Σ_(D|M) w(D) / [D · ord_D(2)],   ord_1(2)=1.

Indeed 1/r=Σ_(D|r)w(D)/D, and D divides 2^k−1 on exactly one residue class of k modulo ord_D(2). For l^j the order is d l^max(0,j−v): raising a number congruent to one modulo l to the lth power increases its l-adic valuation difference by one, by the binomial expansion for odd l; powers coprime to l leave that valuation unchanged. Substituting gives the formula.

The reduced denominator of θ(l^a) is exactly l^(a+max(0,a−v)). Its finite base-l expansion has exactly a nonzero digits, all equal to I, at the displayed exponents. There are no carries, and the last digit is nonzero mod l. **Within the prime-power family, one exact rational exponent recovers l, a, ord_l(2), and the lift depth v whenever the first gap is visible** (otherwise it certifies v≥a). Consecutive increments start with drop ratio 1/l and switch to 1/l². This reads the same lift boundary even when the order at the prime alone would not distinguish it. At 1093 and 3511 the first two digits are consecutive; they have d=364 and 1755 respectively, and v=2 in each case.

There is a literal connection to the old 820 normalization: θ(3⁴)=820/2187, with 820=1+9+81+729. Here 2187=3⁷=2·1093+1 and 1093=1+3+⋯+3⁶. These equalities explain the occurrence of 820 in this exponent; they do not imply an aliquot or Fermat-primality result.

## Composite odd parts are not independent unless the clocks are coprime

For M=∏ l_i^a_i, define X_i(k)=1/gcd(l_i^a_i,2^k−1), with k uniform on one common period. Then

    ∏ E X_i ≤ E ∏ X_i ≤ ∫_(0)^1 ∏ F_i^(−1)(u) du,

where F_i is the distribution function of X_i and F_i^(-1) is its quantile. The left inequality is equality **exactly if the maximal orders ord_(l_i^a_i)(2) are pairwise coprime**. The right inequality is equality **exactly if all threshold orders ord_(l_i^j)(2) are nested by divisibility**. The right side is the common-uniform coupling of the separate clocks.

For the left bound, truncated prime valuations of a uniform k modulo the common period are independent by CRT; every X_i is a nonincreasing function of them. For increasing or decreasing functions in the same direction on a product probability space, the covariance is nonnegative by conditioning one coordinate at a time, starting from the one-coordinate identity 2 Cov(f,g)=E[(f(u)−f(u'))(g(u)−g(u'))]. The inequality iterates because products of positive decreasing functions are decreasing. If two orders share a coordinate prime, both conditional means on that coordinate strictly change somewhere (hold all other necessary divisibilities with positive probability). Taking the lowest and highest valuations gives strictly positive covariance. This pair then makes the product inequality strict. Coprime orders use disjoint coordinates, so give independence.

For the right bound, use the integral of joint upper-tail probabilities, each bounded by the minimum of the marginals. This minimum is realized by the common-uniform quantiles. An upper threshold on any X_i is, apart from trivial cases, the complement of one order-divisibility event. The upper thresholds are nested exactly when those orders are nested. If two are incomparable, each has a positive-probability region missing the other, so the upper bound is strict on a positive-measure range of thresholds (leave all other thresholds below their minimum). These comparisons concern α=1−θ, so shared clocks *reduce* the decay compared to treating prime factors independently. Example: α(15)=3/5, strictly above α(3)α(5)=8/15, whereas α(21)=α(3)α(7)=10/21.

## Fermat prefix: complete synchronization, regardless of primality

Let F_i=2^(2^i)+1 and M_k=∏_(0≤i<k) F_i=2^(2^k)−1. Every divisor greater than one of F_i has doubling order exactly 2^(i+1): 2^(2^i) is minus one modulo that divider. Consequently the *whole* Fermat factor switches on at that valuation level, even if composite. The prefix clocks are nested, with the exact exponent furnished by

    α(M_k) = Σ_(r=0)^(k−1) 2^(−r−1)/(2^(2^r)−1)
              + 2^(−k)/(2^(2^k)−1).

This follows by conditioning on v₂(k')=r for the sampled degree k'. At most the first r Fermat factors can contribute. Hence θ(M_k) increases to about 0.408087758446. The same rule holds at the first composite Fermat factor: the *saturated full-factor clock* cannot serve as a Fermat-primality test. To see the individual arithmetic one must expose smaller divisors or a separate mark. This is a statement about the family of fixed-M decay exponents, not a uniform joint limit where M grows with graph order.

## Replay

The script compares the Möbius formula to exact one-period averaging for all 256 odd M through 511, checks small prime-power formulas and the two explicit Wieferich cases, and independently replays the first six full Fermat prefixes and coprime/shared clock examples.

```js

const gcd=(a,b)=>b?gcd(b,a%b):a;
function frac(a,b){const d=gcd(a<0n?-a:a,b);return [a/d,b/d];}
const add=([a,b],[c,d])=>frac(a*d+b*c,b*d);
const neg=([a,b])=>[-a,b];
function order(M){if(M===1n)return 1;let x=2n%M,d=1;for(;x!==1n;d++)x=(x*2n)%M;return d;}
function direct(M){if(M===1n)return [1n,1n];const L=order(M);let x=1n,A=[0n,1n];for(let i=1;i<=L;i++){x=(x*2n)%M;A=add(A,[1n,gcd(M,x-1n)]);}return frac(A[0],A[1]*BigInt(L));}
function mobiusDivisors(M){
 let F=[[1n,1n]],y=M;
 for(let p=3n;p<=y;p+=2n){
   if(p*p>y)p=y;
   if(y%p)continue;
   const G=F.slice();let P=1n;
   while(y%p===0n){y/=p;P*=p;F.push(...G.map(([d,w])=>[d*P,w*(1n-p)]));}
 }
 return F;
}
function mob(M){let s=[0n,1n];for(const [d,w] of mobiusDivisors(M))s=add(s,[w,d*BigInt(order(d))]);return s;}
function modpow(a,e,m){let t=1n;while(e){if(e&1n)t=t*a%m;a=a*a%m;e>>=1n;}return t;}
function primeLaw(l,a){
 const d=BigInt(order(l)), idx=(l-1n)/d;
 let v=0,p=l;while(modpow(2n,d,p)===1n){v++;p*=l;}
 let theta=[0n,1n],deltas=[];
 for(let j=1;j<=a;j++){const x=[idx,l**BigInt(j+Math.max(0,j-v))];deltas.push(x);theta=add(theta,x);}
 if(theta[1]!==l**BigInt(a+Math.max(0,a-v)))throw Error("denominator");
 return {d:String(d),v,theta:theta.map(String),deltas:deltas.map(x=>x.map(String))};
}
for(let m=1n;m<=511n;m+=2n)if(String(direct(m))!==String(mob(m)))throw Error("divisor sum");
for(const l of [3n,5n,7n,17n,1093n,3511n]){
 const R=primeLaw(l,4);if(l<=17n&&String(R.theta)!==String(add([1n,1n],neg(direct(l**4n))).map(String)))throw Error("prime power");
 console.log(String(l),R);
}
let m=1n;
for(let k=1;k<=6;k++){
 m*=(1n<<(1n<<BigInt(k-1)))+1n;
 let A=[0n,1n];for(let r=0;r<k;r++)A=add(A,[1n,(1n<<BigInt(r+1))*((1n<<(1n<<BigInt(r)))-1n)]);
 A=add(A,[1n,(1n<<BigInt(k))*m]);if(String(A)!==String(direct(m)))throw Error("Fermat clock");
 console.log(k,add([1n,1n],neg(A)).map(String));
}

for(const [a,b,w] of [[3n,7n,0],[3n,5n,1],[5n,7n,0],[7n,13n,1]]){
 const x=direct(a),y=direct(b),t=direct(a*b), prod=frac(x[0]*y[0],x[1]*y[1]);
 const diff=t[0]*prod[1]-t[1]*prod[0];
 if((w&&diff<=0n)||(!w&&diff!==0n))throw Error("clock correlation");
 console.log(String(a),String(b),t.map(String),prod.map(String));
}

```
