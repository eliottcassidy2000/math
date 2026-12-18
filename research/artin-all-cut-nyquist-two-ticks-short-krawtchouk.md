# The exact all-cut Nyquist loss two ticks below cancellation

Continue [Lagrange's one-tick deficit](https://github.com/eliottcassidy2000/math/commit/307d23d49c5e7ba9da21fa409b9eae15a97da47f). For r>=3 ports and exactly T=r−3 ticks divided between them, set m=floor((r−1)/2). The exact minimum worst absolute proper-cut reading is

    t = 1 / (binom(r−1,m)−1).

The optimal exchangeable parity law is unique. For odd r it is unique without exchangeability. For even r the full optimum face has dimension binom(r,r/2)/2−r+1, consisting of middle-degree Fourier perturbations of the exchangeable optimum, subject to positivity. In particular at six ports and three ticks the all-cut optimum is 1/9; the [1/5 case under exact singleton cancellation](https://github.com/eliottcassidy2000/math/commit/6312b8f01b82bba22b6d6804858ad7fb47de4d03) optimizes over a strictly smaller class. The 1/9 construction still achieves the full *integrated* singleton budget T/r.

## From forbidden unit vectors to a sharp dual bound

Complement all physical parity bits. The new state C has odd Hamming weight. The reachable states are exactly the odd states other than the r unit vectors, since original physical weights can be T,T−2,... and complementing replaces them with weights 3,5,... . Absolute cut readings are unchanged. On the odd coset, choose Fourier representatives S of size at most r/2, one from each complementary pair; the middle-size representatives exist only for even r. Write F(S)=E[(-1)^|C∩S|]. Fourier inversion at each missing unit vector e_i, with the order 2^(r−1) cleared, says

    0 = 1 + sum_(S nontrivial representative) F(S) (-1)^1_(i∈S).

Averaging over i gives coefficients 1−2|S|/r. At middle degree this coefficient is zero. At all smaller positive degrees the coefficient is strictly positive, and their sum is

    sum_(j=1)^m [binom(r−1,j)−binom(r−1,j−1)] = binom(r−1,m)−1 = D.

Consequently max|F(S)| is at least 1/D. Equality forces F(S)=−1/D at every smaller positive degree, irrespective of any middle-degree choices.

## The simultaneous primal certificate

Set all middle readings to zero and all small ones to −1/D. Let K_j^r(w) be the coefficient of z^j in (1−z)^w(1+z)^(r−w). At a state of odd weight w, inversion then gives

    μ(C) = [1−(sum_(j=1)^m K_j^r(w))/D] / 2^(r−1).

The partial sum including j=0 equals K_m^(r−1)(w−1) (divide the generating polynomial by 1−z). It is at most binom(r−1,m): it is a sum of that many unit signs, and at w=1 all signs are positive. Thus μ is a nonnegative law vanishing at all forbidden states and it attains the bound.

For odd r all the Fourier coefficients were forced. If r is even, exchangeability forces each middle reading equal to its complement, but odd parity makes it the negative of its complement, hence zero. Without exchangeability, middle-degree perturbations must satisfy the r missing-state equations and coefficient magnitudes <=1/D with positivity elsewhere. Their column vectors in the missing-state equations are balanced sign vectors, one from each antipodal pair. Their span is the sum-zero hyperplane: take the difference of two balanced vectors obtained by swapping one plus with one minus. The symmetric solution gives strictly positive mass at every reachable state when r is even, since for 0<w−1<r−1 the signs in K_m^(r−1)(w−1) cannot all agree. So there is a relatively open neighborhood in the null space, proving the stated dimension.

## Integrated singleton budget is preserved

For the original parity bits the probability of 1 is (1−1/D)/2, by the forced singleton Fourier coefficient after complementing. As in [the one-tick-short lift](https://github.com/eliottcassidy2000/math/commit/307d23d49c5e7ba9da21fa409b9eae15a97da47f), add the leftover tick pairs to distinct zero positions uniformly. The marginal has support {0,1,2}, mean T/r, and masses p_j with p_0−p_2=1−T/r>0 and p_1<1/2. Its polynomial has no interior root: for a complex pair the product of moduli is p_0/p_2>1; for real roots, both are nonpositive, at most one lies inside, and P(−1)>0 excludes that possibility. The linear case also has no interior root. Hence the one-sided integrated mean bound is saturated at all ports. This lift makes no claim about optimal integrated higher cuts or about continuous non-grid clocks.

## Archive transfers

- [Forbidden sector in a lower-only Hadamard switch](https://github.com/eliottcassidy2000/math/commit/c4e93f57ea069fa8ab7a07df4984b6e184b5e5c0): the exceptional physical cells force coupled Walsh reports rather than independent deletion charges.
- [Decimal Collatz towers and continuation fibers](https://github.com/eliottcassidy2000/math/commit/0f41e26ac0a3155772c6c24301ed8a0ad4cc0f49): arithmetic parity helps construct a quotient but does not itself decode the arithmetic source.
- [Farey/Berggren near-axis fence](https://github.com/eliottcassidy2000/math/commit/a37bae617484dd05a763708bdb27f9575eb2427e): here the forbidden boundary admits a single averaged certificate that matches the full construction exactly, unlike an arithmetic sieve fence.

The following integer Walsh replay checks 524,280 states through r=18. All integer intermediates in that range are exact in JavaScript.

```js
const pop=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
function bin(n,k){if(k<0||k>n)return 0;let c=1;for(let i=1;i<=k;i++)c=c*(n-i+1)/i;return c;}
function wht(a){for(let k=1;k<a.length;k*=2)for(let i=0;i<a.length;i+=2*k)for(let j=i;j<i+k;j++){let v=a[j],w=a[j+k];a[j]=v+w;a[j+k]=v-w;}}
let checked=0;
for(let r=3;r<=18;r++){
 const P=2**r,m=Math.floor((r-1)/2),D=bin(r-1,m)-1;
 const v=Array.from({length:P},(_,x)=>{let j=pop(x);return j===0?D:j===r?-D:j<=m?-1:j>=r-m?1:0;});
 wht(v);
 if(v.some((z,x)=>z<0||(pop(x)%2===0||pop(x)===1)&&z!==0))throw Error('support');
 if(v.reduce((a,b)=>a+b)!==P*D)throw Error('mass');
 wht(v);
 if(v.slice(1,-1).some(z=>Math.abs(z)>P)||!v.slice(1,-1).includes(P))throw Error('spectral radius');
 checked+=P;
}
console.log({checked});
```
