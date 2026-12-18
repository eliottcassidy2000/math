# Triple-logarithmic cooling for the split-digit twin gate

2026-12-18. This improves the unconditional filter error in [the circle/split-shell dictionary](https://github.com/eliottcassidy2000/math/blob/f6e5341899c57137c9e6c45298f509c72ce9a48c/research/fermat-narcissistic-circle-split-shell-twin-deficit.md): the number of nontrivial split-digit fixed points at odd n is D(n)=tau(n)-2. Write E(n)=D(n)+D(n+2), T(X)=# twin-prime starts 5<=n<=X, n=5 mod 6, and Z_t=sum exp(-tE(n)) over the same starts. A crude bound needed t>(1+epsilon)log log X. The following unconditional bound lowers this to half an *iterated logarithm further down*. This is a statement about false-positive mass, not the still-open main term.

## 1. Uniform two-form almost-prime count

Put L=max(2,log log X), and R(n)=Omega(n)+Omega(n+2), with prime factors counted with multiplicity. For n>sqrt X, n=5 mod 6, let N_r count starts with R(n)=r. For absolute C and H=L+C, uniformly in r>=2,
```
N_r <= C r^3 (4/3)^(r-2) H^(r-2) X/(log X)^2.                 (1)
```
Here and below enlarge C where necessary; the factor 4/3 is explicit, and the other absolute constants need not be evaluated.

Proof. Choose Y=max(2,X^(1/(100r))). Let d and e be the entire Y-small-prime parts of n and n+2, including multiplicity. They are coprime and prime to 6. Both original values have at least one factor >Y: if Y=2 they are odd, otherwise a value with only small factors would be <=Y^r=X^(1/100)<sqrt X. Hence Omega(d)+Omega(e)<=r-2, and de<=X^(1/100) (if Y=2, d=e=1).

For fixed d,e, CRT gives n=n0+6de u with 1<=n0<=6de. Both Q1=n/d=6e u+n0/d and Q2=(n+2)/e=6d u+(n0+2)/e must be Y-rough, meaning no prime <=Y divides them. These primitive linear forms have resultant 12 up to sign and product discriminant 144 independent of the extracted divisors. They have no root at 2 or 3, two distinct roots at any p>=5 not dividing de, and at most one root otherwise (in fact one). There is no fixed prime factor.

Use Nair--Tenenbaum, [Short sums of certain arithmetic functions, Corollary 3](https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf#page=6) with each f(m)=1[P^-(m)>Y], where f(1)=1. It has A=B=1 in their class since multiplying cannot increase the indicator. Their uniformity in f and polynomial coefficients is important: g=2, k=2, r_irred=2, fixed discriminant 144; all remaining parameters can be fixed. Put U=X/(6de)+O(1), split u in [0,U] into dyadic intervals above sqrt U, and bound the remainder trivially. On these intervals x>=sqrt U/2 >> ||Q1 Q2||, since norm O(de) and de<=X^.01. The product of the local factors is O((4/3)^(Omega(d)+Omega(e))/(log X)^2): away from 6 and de it is the usual dimension-two product by Mertens; at p|de the ratio (1-1/p)/(1-2/p)<=(4/3). A primitive linear form has at most one root mod any m, so the harmonic sum in that corollary is at most
```
prod_(Y<p<=x) (1-1/p)^(-1) << log X/log Y << r.
```
(The Y=2 case also satisfies this bound since r >= log X/(100 log 2).) Summing dyadic lengths gives O(r^2 (4/3)^(r-2) X/(de log^2 X)); the sqrt U discarded terms are absorbed for large X.

Sum over small parts. For S=sum_(p<=Y)1/p<=H, the sum of 1/d over Omega(d)=j and factors <=Y is at most S^j by listing ordered prime products, overcounting harmlessly. Thus the double reciprocal sum for Omega(d)+Omega(e)<=r-2 is <=sum_(j=0)^(r-2)(j+1)H^j<=2r H^(r-2). This proves (1) uniformly including r growing with X. No lower sieve estimate and no prime-pair conjecture has been used.

## 2. Cooler positive partition and the real arithmetic target

Discard n<=sqrt X and the starts where either n or n+2 is a proper prime power; in total O(sqrt X) starts (each power a^k, k>=2, is included in the elementary count). For every surviving prime or composite with at least two distinct prime factors, tau(m)>=2 Omega(m). For a prime the equality is clear; for two positive exponents a,b, (a+1)(b+1)>=2(a+b). Appending another factor exponent c preserves the inequality since (a+b)(c+1)>=a+b+c. Therefore E(n)>=2(R(n)-2). False positives on this retained set have R>=3.

Let q=e^(-2t), eta=(4/3)H q. By (1),
```
0 <= Z_t - T <= O(sqrt X) + C X/log^2 X * sum_(j>=1)(j+2)^3 eta^j.
```
In particular for eta<=1/2,
```
Z_t - T << sqrt X + X/log^2 X * (log log X) e^(-2t).          (2)
```
Thus at t=(1/2) log log log X + w(X) with ANY w(X)->infinity, Z_t and T agree to o(X/log^2 X). At t=(1/2)log log log X+c, with sufficiently large constant c, the normalized error is O(e^(-2c)). This improves the earlier log log X scale, without claiming necessity of the half coefficient. The sharp remaining target is Z_t~2 C2 X/log^2 X at this much warmer temperature; C2=prod_(p>2)(1-1/(p-1)^2). By (2) it is equivalent to the twin-prime Hardy--Littlewood triangle deficit vanishing at its normalized scale. No main-term proof follows from (1).

## 3. Bounded-noise extrapolation on dyadic temperature probes

Remove starts where n or n+2 is a square (O(sqrt X)); a twin is never removed. Odd squares cannot differ by 2, and tau is odd iff square, so the remaining powers E/2 are nonnegative integers. Put F_X(q)=sum q^(E/2)=T+sum_(m>=1) a_m q^m over this nonsquare bank. Outside the O(sqrt X) prime-power and small-start exceptions, (1) gives a_m << (m+2)^3 ((4/3)H)^m X/log^2 X, by summing 3<=r<=m+2. Thus scaling q by 1/H removes growth from these positive coefficients.

At dyadic probe nodes q_i=q/2^i, i=0,...,k-1, use the degree-(k-1) Lagrange extrapolant evaluated at 0, P_k. Its weights are w_j=prod_(i!=j)(-q_i)/(q_j-q_i). For a monomial x^m with m>=k the exact interpolation remainder at 0 is (-1)^k prod_i q_i times the complete homogeneous symmetric polynomial h_(m-k)(q_0,...,q_(k-1)); for smaller degrees it is zero. This follows directly from the standard divided-difference identity for monomials (or expand the product of geometric series). Coefficients a_m are nonnegative, so even k gives a lower bound, odd k an upper bound for T. For example
```
2F(q/2)-F(q) <= T <= F(q)/3-2F(q/2)+8F(q/4)/3.
```

There is a uniform error and read-noise control, even with k growing. Since prod q_i=q^k 2^(-k(k-1)/2), and h_s<=q^s/P where P=prod_(i>=1)(1-2^-i)>0 (use the generating product and the factor i=0), the arithmetic coefficient bound gives
```
|P_k-T| << sqrt X + (k+2)^3 * 2^(-k(k-1)/2) * eta^k * X/log^2 X,
```
for eta<=1/2. For the exceptional O(sqrt X) starts, bound both their retained probe values and extrapolated value using the weight norm below. To see that norm is uniformly bounded, put a=k-1-j. Then |w_j|<=2^(-a(a+1)/2)/P^2, so sum|w_j|<=P^-2 sum_(a>=0)2^(-a(a+1)/2)<20. For the explicit inequality, P>=(1/2)(3/4)(7/8)(15/16)(15/16)>0.2883 and the series is <1.65. Consequently per-probe additive error delta in the same scale costs at most 20 delta, independent of k. One can cool by more probes rather than requiring exponentially precise measurements. The nodes are distinct hypothetical readouts, not independent prime samples.

## 4. Exact rational replay

Use q=1/20 for the following finite tests, not a statement that q stays suitable as X goes to infinity. The exact floor for odd-k and ceiling for even-k interpolants give the integer brackets:
```
 X           T        k=1 upper   k=2 lower   k=3 upper   k=4 lower   k=5 upper
 10,000      204      232         204         204         204         204
 100,000     1223     1438        1219        1223        1223        1223
 1,000,000   8168     9833        8126        8168        8168        8168
 10,000,000  58979    72123       58616       58982       58979       58979
```
Five exact partition-function evaluations determine 58,979 by bracketing at 10M. Computing the weights here still used a divisor sieve over all starts; this is not a faster prime enumeration algorithm. It is a quantitative recovery theorem for weighted probes.

```js
const X=10000000,tau=new Uint16Array(X+3);
for(let i=1;i<tau.length;i++)for(let j=i;j<tau.length;j+=i)tau[j]++;
function gcd(a,b){if(a<0n)a=-a;if(b<0n)b=-b;while(b){let t=a%b;a=b;b=t}return a}
function fr(a,b=1n){if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]}
function add(a,b){return fr(a[0]*b[1]+a[1]*b[0],a[1]*b[1])}
function mul(a,b){return fr(a[0]*b[0],a[1]*b[1])}
function val(def,d){let M=Math.max(...def.keys()),p=0n;for(let j=M;j>=0;j--)p=p*d+BigInt(def.get(M-j)||0);return fr(p,d**BigInt(M))}
function ext(def,k){let ans=fr(0n);for(let j=0;j<k;j++){let d=20n*(1n<<BigInt(j)),w=fr(1n);for(let i=0;i<k;i++)if(i!==j){let e=20n*(1n<<BigInt(i));w=mul(w,fr(-d,e-d))}ans=add(ans,mul(w,val(def,d)))}return ans}
function floor(x){let q=x[0]/x[1];return x[0]<0n&&x[0]%x[1]!==0n?q-1n:q}
const H=[10000,100000,1000000,10000000],def=new Map(),out=[];let count=0;
for(let n=5,k=0;n<=X;n+=6){let E=tau[n]+tau[n+2]-4;if(!(E%2))def.set(E/2,(def.get(E/2)||0)+1);if(E===0)count++;
 if(n+6>H[k]){let vals=[];for(let j=1;j<=5;j++){let y=ext(def,j);let bound=j%2?floor(y):-floor([-y[0],y[1]]);vals.push(Number(bound));}out.push([count,...vals]);k++}}
if(JSON.stringify(out)!=='[[204,232,204,204,204,204],[1223,1438,1219,1223,1223,1223],[8168,9833,8126,8168,8168,8168],[58979,72123,58616,58982,58979,58979]]')throw Error("rational brackets");
```

## Three new archival bridges and the bigger picture

- [March tournament hard-core partition](https://github.com/eliottcassidy2000/math/commit/234eb67ba37d5fbcbfc183cf2f89798e79bd2a17): disjoint odd-cycle packings are independent sets of the conflict graph, and the independence polynomial is a fugacity partition function. Here the digit-shell multiplicities provide the energy bins instead. A positive partition can be analytically probed without equating the two carriers. No claim about finite graph phase transitions is needed.
- [July potential-theory equi-family / Monsky lead](https://github.com/eliottcassidy2000/math/commit/5b9d0388c8260e5cc4e2c7091dc033cb16221557): the root-of-unity configuration maximizes the modulus of the Vandermonde determinant (Hadamard's row-norm inequality with equality for the Fourier matrix). This motivates conditioning before comparing energy; the archived Monsky application was a proposal, not solved Lonely Runner. Here the controlled coefficient growth comes from conditioning on exact small prime parts rather than treating all integer boards equally.
- [March Cayley-rapidity transform](https://github.com/eliottcassidy2000/math/commit/b2c16df62a279ca88119fc5887fd01aede1dfa24): arctanh(4/5)=log 3, arctanh(3/5)=log 2, arctanh(2/5)=(log 7-log 3)/2. Logs turn local multiplicative ratios into additive modes. Here log q is the continuous cooling direction of a discrete divisor-rank statistic; the local CRT factors control its global analytic envelope. This is not the unpublished absolute-shtuka construction or a new theorem about it. The useful abstract form is a uniform sieve plus a positive graded partition and an exact, stable extrapolation to the zero-grade count.
