# Exact equal-mean comparison between two clean prime wheels

The [Poisson-binomial factorization](https://github.com/eliottcassidy2000/math/blob/52e6d0811aed29c23e7d07694f425a7be1b496ad/research/gilbreath-wheel-collision-free-tail-poisson-binomial.md) compares a clean CRT tail with an equal-mean binomial. We can also compare two clean tails *directly at equal mean*: balancing their log-survival factors makes the final count larger for every convex cost. In particular, it raises the probability of complete clearance. This is separate from arranging a fixed bank for early stopping.

For clean prime $i$ let $a_i$ be the number of endpoint-compatible residues, $h_i=1/a_i$ the individual deletion weight, and $s_i=1-h_i$. At conjunction of two primes keep $S=s_1s_2$ fixed. If $j$ sites enter the pair, its probabilities of losing 0, 1 or 2 sites are
$$
1-j(1-S)+j(j-1)h_1h_2,\qquad
j(1-S)-2j(j-1)h_1h_2,\qquad
j(j-1)h_1h_2.
$$
These follow either by conditioning on the first step or by multiplying the two generating-polynomial operators in the [exact tail recursion](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md).

At fixed $S$, a more balanced pair has smaller $s_1+s_2$ and hence larger $h_1h_2=1+S-(s_1+s_2)$. Raising this parameter moves mass symmetrically out of the middle count. The change in any convex expected cost $g$ is the increase in the parameter times the nonnegative number $j(j-1)[g(j)+g(j-2)-2g(j-1)]$ (zero if $j<2$). This includes $g(j)=[j=0]$, which is convex on the nonnegative integers; it does not include arbitrary cutoff indicators.

The clean operators commute because each is identity plus a scalar times $(1-z)d/dz$. Thus put the changed pair at the end and condition on the count entering it. Its two survival factors can be moved closer at fixed product without changing any other factor. Repeating such moves shows that any bank obtained by balancing log-survival factors dominates the original in convex order. For real-rate banks of fixed length and fixed product, the bank with identical rates is the upper extremum, by repeated averaging and continuity. The statement requires admissible rates for the initial number of sites, and says nothing about independence of actual primes.

## A literal equal-mean example

With the eleven shift-30 endpoints, all primes above 335 are clean. Compare $\{353,1747\}$ with $\{359,1607\}$. Their allowed-residue counts are $(342,1736)$ and $(348,1596)$, both with survival product $19085/19152$. The second is more balanced. Starting with two sites, its complete-clearance probability is $2/555408$ rather than $2/593712$, exactly **$31/29$ times** as large.

```js
const P=[[353,1747],[359,1607]];
for(const p of P.flat())
 for(let d=2;d*d<=p;d++)if(p%d===0)throw Error("prime");
const A=P.map(row=>row.map(p=>p-11));
for(const [a,b] of A)if((a-1)*(b-1)*19152!==a*b*19085)
 throw Error("survival ratio");
if(A[0][0]*A[0][1]*29!==A[1][0]*A[1][1]*31)
 throw Error("clearance ratio");
```
