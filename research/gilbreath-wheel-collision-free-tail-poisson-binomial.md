# A collision-free prime-wheel tail is exactly Poisson-binomial

The [lossless marked-to-count switch](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md) makes the tail a pure-death count chain. The count has an exact independent representation: **not identical Bernoulli indicators, but a sum of independent Bernoulli variables with generally unequal parameters**. The physical sites still do not survive independently. Equal-mean binomial survival bounds every convex loss from above and can substantially overestimate complete clearance.

## Real roots under one prime

Let $m$ be the fixed count just after the address-sensitive stage, and let $a_q$ be the number of legal residues at a collision-free prime $q$. Necessarily $a_q\ge m$. A live count $j$ drops by one with probability $j/a_q$. Thus for its probability generating polynomial $F(z)$ one step is exactly
$$
F(z)\ \longmapsto\ F(z)+\frac{1-z}{a_q}F'(z).
$$
Start with $F(z)=z^m$. This operator preserves real nonpositive roots whenever the degree $d$ is at most $a_q$. First suppose the roots $r_1<\cdots<r_d\le0$ are distinct and the leading coefficient is positive. At $r_i$, the transformed value has the sign of $F'(r_i)$, since $1-r_i>0$, and the signs alternate. This locates $d-1$ roots between successive roots. If $a_q>d$, the leading term has factor $1-d/a_q>0$, and the sign at $-\infty$ locates one more root to the left. If $a_q=d$, the degree drops and the $d-1$ intervals suffice. Repeated roots follow by continuity, allowing roots to escape to infinity when the degree drops. The transform is never the zero polynomial since its value at 1 is unchanged.

Factor the final polynomial at its nonpositive roots and normalize each factor at 1. Each is $1-p_i+p_i z$ for a $p_i\in[0,1]$, and degree lost in a step can be padded by zero parameters to recover $m$ terms. Thus the survivor count is Poisson-binomial, including deterministic endpoints. This is conditional on a fixed incoming count. A mixture over differing incoming counts is not claimed to have this factorization.

## Two useful comparisons with the same-mean binomial

Put $s=\prod_q(1-1/a_q)$ and $u=\prod_q(1-2/a_q)$, for $m\ge2$. The [factorial moments](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md) then give
$$
\frac1m\sum_i p_i=s,\qquad
\sum_i(p_i-s)^2=m(m-1)(s^2-u).
$$
The second expression is exactly the variance reduction relative to $\operatorname{Binomial}(m,s)$.

For any convex cost on the count, the matched binomial has at least as large an expectation. To verify, average two Bernoulli parameters at fixed sum. Conditional on the remaining count $j$, the coefficient of their product in the expectation is the nonnegative second difference $g(j+2)-2g(j+1)+g(j)$. The product grows when averaging; iterate to equality of the parameters. This comparison does **not** order arbitrary cutoff probabilities.

Complete clearance has its own comparison, in the useful direction:
$$
\Pr(N=0)\ \le\ (1-s)^m\,
  \exp\!\left(-\frac{m(m-1)}2(s^2-u)\right).
$$
Indeed it is $\prod_i(1-p_i)$, and $\log(1-x)$ has second derivative at most $-1$ on $[0,1)$; expand each term around $s$ and use the exact quadratic deficit. An atom at $p_i=1$ makes the left side zero. If fewer primes remain than sites, complete clearance is impossible in the literal chain even though a matched binomial can give it positive probability.

For a concrete finite comparison, start with $m=40$ and use only primes $335<q\le4001$ against the eleven shift-30 endpoints. Each such prime has $a_q=q-11$. The mean is about $28.0473$, but the exact zero probability is about $1.55\cdot10^{-22}$, versus about $1.04\cdot10^{-21}$ for the same-mean binomial. No endpoint primality or actual consecutive-prime claim follows.

```js
const ps=[];for(let p=2;p<=4001;p++)if(ps.every(q=>q*q>p||p%q))ps.push(p);
const m=40;let F=Array(m+1).fill(0);F[m]=1;
let s=1,u=1;
for(const p of ps)if(p>335){
 const a=p-11;
 F=F.map((prob,j)=>prob*(1-j/a)+(F[j+1]??0)*(j+1)/a);
 s*=1-1/a;u*=1-2/a;
}
const mean=F.reduce((z,p,j)=>z+j*p,0);
const variance=F.reduce((z,p,j)=>z+(j-mean)**2*p,0);
if(Math.abs(mean-m*s)>1e-10 ||
 Math.abs(m*s*(1-s)-variance-m*(m-1)*(s*s-u))>1e-10 ||
 !(F[0]>1.54e-22&&F[0]<1.57e-22))throw Error("tail check");
```

The finite CRT model permits both an exact count compression and a subsequent exact probabilistic factorization. Neither licenses independent-prime heuristics for the actual endpoint search.
