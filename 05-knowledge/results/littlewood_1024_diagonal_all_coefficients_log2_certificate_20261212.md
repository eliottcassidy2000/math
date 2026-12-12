# The diagonal 1024 family is completely classified

2026-12-12. This removes the coefficient cutoff from [Riemann's single-candidate binary rails](https://github.com/eliottcassidy2000/math/blob/8114da37ef1849c4f06c6129c5e615f54b0f80a9/05-knowledge/results/riemann_diagonal_cube_clock_single_candidate_and_logarithmic_rail_20261212.md).

**Theorem.** For positive integers c,X,Y, the solutions of
```
2^(cX+1) = (cX+1)^Y + c·2^X
```
are exactly (c,X,Y)=(1,1,1) and (3,3,3). The proof gives an elementary, effective bound for the logarithmic approximation, so no unbounded search or measured decimal precision is assumed.

## Rational separation of log 2

For any integer h and positive integer A,
```
|log 2 − h/A| > 1/(2^36 A^16).
```
Here is a self-contained bound, not an optimized irrationality measure. Write d_n=lcm(1,…,n) and
```
I_n = ∫_1^2 ((x−1)(2−x))^n / x^(n+1) dx.
```
Expanding the numerator and integrating yields d_n I_n=a_n log 2−b_n with integers a_n,b_n. For a negative power integral with denominator r≤n, the term's 2^r denominator from evaluation at x=2 cancels: the coefficient of x^(n−r) in the numerator is divisible by 2^r, since in every contribution the power chosen from (2−x)^n is at most n−r. The coefficient of x^n gives the log term, and the sum of absolute coefficients is at most 6^n.

We have d_n≤4^n. Indeed, d_m divides d_ceil(m/2) times the central binomial coefficient: for each maximal prime power p^j≤m exceeding ceil(m/2), the smaller lcm already contains p^(j−1), and the jth floor in the binomial valuation supplies p. Induct using the central binomial bound 2^(m−1), which follows by symmetry for odd m and Pascal's identity for even m. Therefore |a_n|≤24^n. Since (x−1)(2−x)/x has maximum 3−2√2, and has minimum 1/6 on [4/3,3/2], we have
```
1/(9·6^n) ≤ I_n ≤ (3−2√2)^n,
0 < d_n I_n < (7/10)^n.
```
Choose n=2 ceil(log₂(2A)); then d_n I_n<1/(2A), and 2^n<16A². If a_n h/A−b_n is nonzero, its magnitude is at least 1/A. Subtraction gives |log 2−h/A|≥1/(2A·24^n). If it is zero, use positivity instead to get |log 2−h/A|≥1/(9·144^n). Both imply the announced uniform bound using 2^n<16A².

## The exponential rail and the remaining finite check

Even c is impossible by parity. For odd c≥3 let a=v₂(cX+1). Valuation gives X=aY, with X,a,Y all positive odd integers. Set A=ca, N=2^A, and h=cX+1−N. The equation becomes
```
Y = (N+h−1)/A,
(1+h/N)^Y = 2 − c/2^((c−1)X).
```
The right side is strictly between 1 and 2, so h>0. If h≥A, Bernoulli gives a left side at least 1+Yh/N>2, impossible. Thus 0<h<A, 2^a divides h, and Y is the sole integer allowed by this narrow interval, floor((N−1)/A)+1. Also Y cannot be one since A+1<N. Hence (c−1)X≥A.

Using z−z²/2≤log(1+z)≤z with z=h/N bounds the difference between Y log(1+h/N) and h/A by less than A/N. The right logarithm is within c/N of log 2, since (c−1)X≥A and −log(1−z)≤2z for 0≤z≤1/2. Consequently
```
|log 2 − h/A| < 2A/2^A.
```
For A≥256 this contradicts the rational separation bound: 2^A>2^37 A^17 holds at 256 and the ratio increases thereafter. Thus **ca<256 globally**.

The replay certifies the surviving rails within that bound entirely by integer arithmetic. There are 73 valuation-legal candidates and 17 left after reduction modulo 8 of the odd part. Powers with Y≤32 are evaluated directly. All other candidates have the interval of radius 2A/2^A about h/A disjoint from an exact rational bracket for log 2, obtained by the positive expansion at 1/3. Only (3,3,3) survives.

If c=1, the equation is (X+1)^Y=2^X, so X+1=2^k and k divides 2^k−1. If k>1, its smallest prime divisor p is odd, and the order of 2 modulo p divides k and p−1. Their gcd is one by minimality of p, impossible. Thus k=1 gives X=Y=1.

## Replay

```js
const D=10n**19n,L=6931471805599453094n,U=L+1n,ok=x=>{if(!x)throw Error("certificate")};
let t=0n,q=1n;
for(let j=0n;j<25n;j++){const b=(2n*j+1n)*3n**(2n*j+1n);t=t*b+2n*q;q*=b;}
const R=3n**51n;
ok(t*D>L*q&&(t*R+3n*q)*D<U*q*R);
let checked=0,oddResidue=0,answers=[];
for(let c=3n;c<256n;c+=2n)for(let a=1n;c*a<256n&&(1n<<a)<c*a;a+=2n){
 const A=c*a,N=1n<<A,Y=(N-1n)/A+1n,h=A*Y+1n-N,X=a*Y;
 if(h<=0n||h>=A||!(Y&1n)||((N+h)%(1n<<(a+1n)))!==(1n<<a))continue;
 checked++;
 const z=(N+h)>>a;if((z+c)%8n)continue;oddResidue++;
 if(Y<=32n){if(z**Y+c===(1n<<((c-1n)*X+1n)))answers.push([Number(c),Number(X),Number(Y)]);continue;}
 const p=h*D,e=2n*A*A*D;
 ok(p*N+e<L*A*N||p*N-e>U*A*N);
}
ok(JSON.stringify(answers)==="[[3,3,3]]");console.log({checked,oddResidue,answers});
```
