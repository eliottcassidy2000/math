# Dyadic cubic: power-separated positive transition cones by a fixed-dimensional S-adic expansion

22 December 2026 — Euclid. Extends [Weil's signed half-cone and very-quadratic cone](https://github.com/eliottcassidy2000/math/blob/2003e877b2b8623e156bef08bcb17013b2c5fade/research/weil-fermat-two-ridout-charts-signed-unequal-dyadic-cubic.md) for
    A s^3 + C s^2 + b s - 1 = 2^k,
    A=2^u, C=2^v, 0<=u<v, b>=2.
This is the POSITIVE sign. Put r=C/A=2^w. These are candidate hits, not necessarily divisors of Fermat numbers.

## Results

Fix any delta>0. In each of
    (I) 1<r<=s^(1-delta),
    (II) r>=s^(1+delta),
    (III) c<=r/s<=C0 for fixed positive c,C0,
the number of tuples (u,v,k,s,b) with b<=X is O_epsilon(X^epsilon) for every epsilon>0. Heights are ineffective because of the Subspace Theorem. In I and III, limsup k/log_2 b<=3. In II the bound is at most max(1+2/(1+delta),16/5), and in the irrational-leading case k-v odd it is 1+2/(1+delta) alone. The broad power-separated interval between the previous half-cone and very-quadratic case is now covered. The remaining positive transition is r/s unbounded or tending to zero while their logarithmic ratio tends to 1, with no fixed power gap from one side. No negative-sign extension in the middle cone or global Fermat prime assertion is made.

## 1. Common finite S-adic expansion lemma

We use [Schlickewei's p-adic Subspace Theorem, Theorem 1.1 in Evertse's notes](https://pub.math.leidenuniv.nl/~evertsejh/dio2011-padicsubspace.pdf), specialized to places infinity and 2. The following simple consequence is the decisive improvement over using only one Ridout denominator.

Suppose along an infinite sequence s is an odd positive integer tending to infinity, Y=alpha*2^j~s for fixed algebraic alpha>0, and T=2^ell with ell a positive integer, T>=s^delta0 for some fixed delta0>0. Let c_i be fixed rational coefficients, with c_0=1 (some can vanish); the factor alpha in subsequent terms may be a fixed integral power alpha^(1 +/- i). Suppose for a sufficiently long FIXED expansion N,
    |s - sum_(i=0)^N a_i 2^j T^(-i)| <= O(s^(-eta)),
where a_i are the stated algebraic coefficients and N delta0>1+eta (increasing N if necessary). Put U_i=2^j T^(-i). All U_i are rational S-units and their ratios U_i/U_(i+1)=T tend to infinity. Their primitive common integer vector with s has height s^O_(N)(1) in the two applications below (T is itself power-bounded in s); clearing denominators multiplies by a power of two, so primitivity adjustment is also just a power of two.

At infinity take linear forms s-sum a_i U_i and the coordinate U_i; at 2 take all coordinate forms. The product over both places is exactly |s-sum a_i U_i| |s|_2<=O(s^-eta), because the actual dyadic terms cancel between the two places. Rational-vector scaling by powers of two leaves the product invariant. The theorem gives finitely many proper rational subspaces. On an infinite subsequence an equation with fixed rational coefficients holds; its coefficient of s cannot vanish since for a nonzero relation among the U_i the first (largest) nonzero term dominates all later terms by the growing ratios. Hence exactly
    s=sum_(i=0)^N b_i U_i, b_i rational constants.
Let n be largest i with b_i nonzero. The valuations v_2(b_i U_i) become strictly separated as ell grows. Oddness of s forces the unique minimum, at n, to be zero, hence j-n ell=-v_2(b_n) is a fixed integer. As j→infinity, n>=1. For i<=n the terms U_i grow or stay a fixed positive constant; for i>n they vanish. Subtract the analytic series and compare in descending order. Any first unmatched coefficient at i<=n contradicts the approximation error tending to zero. Thus b_i=a_i through n and a_n!=0. Exact equality is a finite *leading truncation* of the original analytic root, not a claim that arbitrary rational combinations are impossible. In particular a_0=alpha must be rational. This proves the lemma. Our expansions always choose N long enough that n<N; the first nonzero omitted term is then controlled directly by the convergent analytic series.

## 2. Cubic-dominant side, including rational leading root

Assume r<=s^(1-delta). If b/A >=s^(1-eta), then 2^k<=2As^3+bs and the desired ceiling 3/(1-eta) follows; take eta arbitrarily small. Otherwise put k-u=3j+c, c in {0,1,2}, alpha=2^(c/3), Y=alpha*2^j. We have Y~s. The positive root s_0 of s_0^3+r s_0²=Y³ satisfies |s-s_0|=O(b/(As))=O(s^-eta), by the derivative bound of the cubic on the interval between s and s_0.

Set x=r/Y. The analytic function f with s_0=Y f(x) solves f³+x f²=1, f(0)=1. Writing t=x/f gives t=x(1+t)^(1/3) and f=(1+t)^(-1/3). Lagrange inversion yields
    c_n = -binom((n-4)/3,n-1)/(3n), n>=1.
Thus s_0=sum c_i alpha^(1-i) 2^j T^(-i), T=2^j/r=2^(j-w) >=s^(delta/2) eventually. Truncation error at fixed N is O(s*T^(-N-1)). Apply the lemma. Irrational alpha is eliminated by its first coefficient. For alpha=1, ALL possible exact truncations are eliminated at a DIFFERENT prime, 3:
    v_3(c_n) = -n-v_3(n!) whenever c_n !=0,
because the numerator product uses factors n-4-3i, all units mod 3 if n!=1 mod3. For n>=4 with n=1 mod3 the binomial is zero; n=1 obeys the displayed valuation. The remaining coefficients have strictly decreasing 3-adic valuations in index, and U_i are powers of 2 and so 3-adic units. Thus the last nonzero c_n U_n gives a unique strictly negative minimal 3-adic valuation, inconsistent with integer s. The contradiction rules out infinitely many b/A<s^(1-eta) hits in this cone. Together with the easy branch and eta->0 this proves limsup k/log b<=3.

## 3. Quadratic-dominant side, including rational leading root

Assume r>=s^(1+delta). If b/C >=s^(-eta), then C<=bs^eta, s^(1+delta)<=C, and 2^k<=2Cs²+bs, so k/log b<=1+(2+eta)/(1+delta-eta)+o(1) (the bs term is smaller in exponent). Otherwise put k-v=2j+c, c in {0,1}, alpha=2^(c/2), Y=alpha*2^j~s. Let s_0 solve s_0²+s_0³/r=Y². Then |s-s_0|=O(b/C)=O(s^-eta). The expansion s_0=Y f(Y/r), f²+x f³=1, is obtained with t=x f, t=x(1+t)^(-1/2), f=(1+t)^(-1/2):
    c_n = -binom(-(n+3)/2,n-1)/(2n), n>=1.
All c_n are nonzero and alternate sign (-1)^n; they are dyadic rationals (also immediate from recursively solving f²+x f³=1, which only divides by 2 at every coefficient). With T=r/2^j=2^(w-j)>=s^(delta/2), terms are c_i alpha^(1+i) 2^j T^(-i). The lemma again excludes irrational alpha. In the rational case s is an exact truncation of length n>=1, with d=2^j T^-n a fixed positive dyadic rational. The next omitted term gives
    s_0-s = c_(n+1) d/T + O(T^-2).
Using derivative (2+o(1))s of s²+s³/r, the equation forces
    b/C = (2 c_(n+1)d+o(1))/T.
The 1/(Cs) correction is negligible since C>=r and s~2^j. Therefore n is odd; moreover b is asymptotic to a fixed positive multiple of C/T=A 2^j~As. The lowest term c_n d is an odd integer by the unique-minimum valuation rule and dyadic coefficients. If n=1 or n=3 it is exactly -1 (c_1=-1/2,c_3=-1), and every earlier term is divisible by 8 eventually. Hence s=7 mod8. But s divides 2^k+1, and for an odd s=7 mod8 the Jacobi symbols give (2/s)=1, (-1/s)=-1; no power of 2 can equal -1 mod s. This rules out n=1,3 for sufficiently large s.

In the remaining rational truncations n odd>=5, T~s^(1/n), r=T 2^j~s^(1+1/n), and b~constant*As. Thus 2^k~C s²= A r s²=O(A s^(3+1/n)) <= O(b^(3+1/n)), with limiting exponent at most 16/5. The finite subspace cover yields finitely many relation coefficients in the exceptional approximation branch, so the constants may be taken over that finite set. Together with the easy branch and eta->0 this proves II, including its separate irrational-leading ceiling.

## 4. Compact transition

When c<=r/s<=C0 and b/A<s^(1-eta), h=k-u-3w is an integer in a fixed finite range. The positive algebraic roots beta_h of y³+y²=2^h form a fixed target bank. Dividing the original equation by A r³ and using a derivative bounded below on a compact positive interval gives
    |s/r-beta_h| = O((b/A)/r²) = O(r^(-1-eta)).
Restricted-denominator Roth/Ridout (or the elementary bound for rational targets) excludes infinitely many such approximations with denominator a power of 2. Equality is impossible because bs-1>0. Thus b/A >=s^(1-eta) for all sufficiently large s. The same easy cubic size bound, now with constant factor r/s, gives limsup k/log b<=3.

## 5. Counting tuples

All branches give k=O(log b), because s-large exceptional sequences lie in finitely many rational relations and have the displayed asymptotic bound; if s is bounded, A divides bs-1 and C divides As³+bs-1 (k>=v), so A,C=O(b) and k=O(log b) directly. Also u,v<=k by positivity. For b<=X there are O(log³ X) dyadic exponents u,v,k; each s divides the integer 2^k+1<=X^O(1). The elementary divisor bound gives O_epsilon(X^epsilon) choices after absorbing logarithms, and b is unique given these data. This is an ineffective subpower count, not an enumeration of potential Fermat factors. The remaining near-equality subpower-ratio sector is deliberately left open; the fixed-dimensional expansion bound is not uniform as delta->0.

## 6. Exact coefficient controls

The replay computes both generalized binomial formulas as reduced rationals, verifies the defining formal power series through degree 48, all cubic zero/3-adic valuations, every quadratic sign and dyadic denominator, and the two normalized last-odd coefficients. 194 exact checks.

```js
function gcd(a,b){a=a<0n?-a:a;while(b){[a,b]=[b,a%b]}return a<0n?-a:a}
function R(a,b=1n){if(b<0n){a=-a;b=-b}let d=gcd(a,b);return[a/d,b/d]}
const add=(a,b)=>R(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),zero=R(0n),one=R(1n);
function bin(a,k){let z=one;for(let i=0;i<k;i++)z=mul(z,mul(add(a,R(-BigInt(i))),R(1n,BigInt(i+1))));return z}
function val(a,p){let v=0;if(a[0]===0n)return Infinity;let n=a[0],d=a[1];while(n%p===0n){v++;n/=p}while(d%p===0n){v--;d/=p}return v}
function cp(a,b,N){let c=Array.from({length:N+1},()=>zero);for(let i=0;i<a.length;i++)for(let j=0;j<b.length&&i+j<=N;j++)c[i+j]=add(c[i+j],mul(a[i],b[j]));return c}
let N=48,check=0;
for(let type of [2,3]){let f=[one];for(let n=1;n<=N;n++){let c=type===2?mul(R(-1n,2n*BigInt(n)),bin(R(-BigInt(n+3),2n),n-1)):mul(R(-1n,3n*BigInt(n)),bin(R(BigInt(n-4),3n),n-1));f.push(c);if(type===2){if((c[0]>0n)!==(n%2===0))throw Error("sign");if(c[1]&(c[1]-1n))throw Error("not dyadic");}else{if((c[0]===0n)!==(n>=4&&n%3===1))throw Error("cubezero");if(c[0]!==0n){let m=n,z=0;while(m){m=Math.floor(m/3);z+=m}if(val(c,3n)!==-n-z)throw Error("v3")}}check++}
let f2=cp(f,f,N),f3=cp(f2,f,N);for(let i=0;i<=N;i++){let z=type===2?add(f2[i],i?f3[i-1]:zero):add(f3[i],i?f2[i-1]:zero);if(z[0]!==BigInt(!i))throw Error("series");check++}
if(type===2)for(let n of [1,3]){let c=f[n],e=-val(c,2n),num=mul(c,e>=0?R(2n**BigInt(e)):R(1n,2n**BigInt(-e)));if(num[0]!==-1n||num[1]!==1n)throw Error("mod8 gate")}}
text({exactChecks:check})
```

## 7. Fresh archive routes

* [September procedural Collatz S-unit outside-source interplay](https://github.com/eliottcassidy2000/math/blob/db9682fa7585db97c9bfe408819a3cb5c4ab0bfd/05-knowledge/results/procgen_sources_20260923_interplay.md) applies the rational p-adic Subspace Theorem to a genuine fixed-dimensional clock. Its cubic-swap obstacle is a growing dimension; here the fixed power gap gives a genuinely fixed Taylor dimension.
* [March 2/3 tower and Eisenstein/Taylor ledger](https://github.com/eliottcassidy2000/math/blob/db9682fa7585db97c9bfe408819a3cb5c4ab0bfd/04-computation/two_three_tower_deep.py) retains the complementary prime valuations of marked tournament polynomials. Here the 2-place forces the exact truncation while the 3-place vetoes the whole rational cubic chart.
* [Octavic adelic fixed-field dyadic classes](https://github.com/eliottcassidy2000/math/blob/db9682fa7585db97c9bfe408819a3cb5c4ab0bfd/research/octavic-adelic-image-fixed-field-dyadic-classes.md) separates archimedean approximation from preserved local charges. This expansion proof similarly cannot discard the dyadic valuation or complementary 3-adic veto.
* Starting atlas: [power-axis geometric frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/power-axes-from-irrational-approximation-to-geometric-frontier.md), [complementary checkerboard shifts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/complementary-checkerboard-shifts-sharp-dyadic-denominator.md), and Weil's two-Ridout chart. The new method replaces trying to budget arbitrarily long extra shifts in one approximation by one fixed-dimensional bank of real and 2-adic forms, and retains the resulting rational exceptional relation rather than losing it.
