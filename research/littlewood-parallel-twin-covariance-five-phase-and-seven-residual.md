# The parallel-twin covariance has a sharp five-phase sign, not a seven-phase residual

The [quadratic digit-prime covariance](https://github.com/eliottcassidy2000/math/blob/fa50b80a208a840a1c7fa1a6e96ad93bedeeef68/research/narcissistic-quadratic-normalized-series-five-phase-covariance.md) uses two forbidden roots with distance depending on the prime. For *parallel twin primes* the two roots are fixed at distance 2. The normalized shifts have the same sign labels modulo 5, but the new prime 7 destroys single-prime control after the 5-factor is removed. Here “covariance” is of local corrections as a function of the separation, not of observed counts of consecutive primes. See [Gallagher's original singular-series convention](https://doi.org/10.1112/S0025579300016442).

## Formula and uniform interval calibration

Use h=6m to impose the admissible separation class. For p>=5 let c_p(m)=2 at 3m=0 mod p, 1 at 3m=±1 mod p, and 0 otherwise. Define

    F_p(m)=1+(p c_p(m)-4)/(p-2)^2,       S(m)=product_(p>=5) F_p(m).

Thus S(m) is the four-tuple series at {0,2,6m,6m+2}, divided by its mean on this class. For any integer t and interval J with m,m+t in [1,X], the following bounds are uniform, with absolute constants:

    Σ_(m in J) S(m)            = |J| + O(log^4(2X)),
    Σ_(m in J) S(m)S(m+t)       = |J| C(t) + O(log^8(2X)),
    Σ_(m in J) (S(m)-1)(S(m+t)-1) = |J|(C(t)-1) + O(log^8(2X)).

Here |J| is the integer count and

    C(t) = product_(p>=5) (1+(p w_p(t)-16)/(p-2)^4),
    w_p(t) = 6 if 3t=0; 4 if 3t=±1; 1 if 3t=±2; 0 otherwise (mod p).

Indeed, E(c)=4/p and p E[c(m)c(m+t)] is the circular autocorrelation of the three weights (1,2,1), giving w. To make the CRT calculation uniform even in moving t, use the [positive divisor expansion](https://github.com/eliottcassidy2000/math/blob/d80edf3f9fc4cb2ceba66c6c2b497d7d2cded49a/research/littlewood-hardy-littlewood-far-edge-polylogarithmic-series-error.md). Write F_p=a_p(1+c_p/(p−4)), with a_p=p(p−4)/(p−2)^2. Their product a_p converges. A product of two translated nonconstant factors at p splits into single residue classes, dropping incompatible pairs. The sum of the positive nonconstant coefficients at p is at most 8/(p−4)+16/(p−4)^2. For every real input m under consideration, every selected prime divides the nonzero integer

    (3m)(3m−1)(3m+1)(3(m+t))(3(m+t)−1)(3(m+t)+1),

so every present squarefree CRT modulus d is at most D=(3X+1)^6. For d<=D, count a single CRT class with error at most 1; Mertens bounds the sum of coefficients by O(log^8(2X)). For the corresponding infinite density product, restoring d>D costs O(D^(-1/2)) in density since the product of (1 + total nonconstant coefficient / sqrt(p)) converges. This proves the second estimate. The first uses one factor, giving exponent 4. The centered estimate follows by subtraction. The estimates still hold with the local 5-factor removed, by the same argument.

## The sign and what happens after removing five

Modulo 5 the lag factor is 95/81 at t=0, 85/81 at t=±2, and 70/81 at t=±1: ±2 here for physical h would be a different convention, since t is in units of six. More explicitly, 3t=±1 occurs at t=±2 modulo 5, and 3t=±2 at t=±1. These are **the same lag labels as in the quadratic digit model on this six-step indexing**; at the physical shift 6t they are again the same mod 5 because 6≡1. The actual transfer is the prime-by-prime collision law, not a reversal of these particular phase labels.

For all p>=7 the product is bounded below by 1−16/5^4−16/(3·8^3) and above by exp(26/5^4+3/8²). These follow by separating 7, bounding the remaining integer tails by integrals, and using the minimum −16 and maximum 6p−16 in the correction numerator. Multiplying by the three 5-values shows that the covariance is always **negative at t=±1, positive at t=0,±2 modulo 5**. The interval version gives the sign uniformly as soon as |J|/log^8 X tends to infinity.

After removing the 5-factor, the lags t=3 and t=4,249,388 have the **same phase modulo 7 but opposite signs**. At t=3 every factor p>=7 is strictly below 1: the only remaining possible overlap primes are 7 and 11, each in the w=1 case. At t=4,249,388 the factor at 7 is 616/625 as before, while t is divisible by 11,13,17,19,23, giving their maximal factors. The product through 23 is >1.0008. The remaining factors multiply to at least 1−16/(3·26³), which is not enough to reverse the positive sign. This is an exact rational inequality.

The covariance therefore calibrates a built-in oscillation on the far edge, including moving lags, without estimating four simultaneous primes at one shift. It is neither the needed signed forecast error nor an asymptotic prime count. The [critical localized sieve](https://github.com/eliottcassidy2000/math/blob/c216cf25a4173ae21564b9b3680e32b0b4a61692/research/littlewood-narcissistic-carry-pell-hardy-littlewood.md) still leaves that arithmetic step open.

```js
const primes=[5,7,11,13,17,19,23,29,31,37,41,43,47];
const mod=(x,p)=>(x%p+p)%p;
const C=(p,t)=>mod(3*t,p)===0?6:[1,p-1].includes(mod(3*t,p))?4:[2,p-2].includes(mod(3*t,p))?1:0;
for(const p of primes){
 const w=Array.from({length:p},(_,m)=>mod(3*m,p)===0?2:[1,p-1].includes(mod(3*m,p))?1:0);
 for(let t=0;t<p;t++){
  const a=w.map(x=>p*x-4);
  if(a.reduce((z,x,m)=>z+x*a[(m+t)%p],0)!==p*(p*C(p,t)-16))throw Error([p,t]);
 }
}
let A=616n,B=625n;
for(const p of [11n,13n,17n,19n,23n]){const d=(p-2n)**4n;A*=d+6n*p-16n;B*=d;}
const d=3n*26n**3n;
if(A*(d-16n)<=B*d)throw Error("positive residual");
if(4249388%7!==3||[11,13,17,19,23].some(p=>4249388%p))throw Error("lag");
```
