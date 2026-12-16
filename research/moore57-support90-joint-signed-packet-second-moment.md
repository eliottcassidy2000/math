# A joint signed-packet budget in the 90-site Moore-57 equality case

In the [90-site mod-five equality configuration](https://github.com/eliottcassidy2000/math/blob/31352c05c52490e8bc0c0c033344ddd4ad890c00/research/moore57-mod-five-eigenword-support-at-least-ninety.md), the two signs' 90 five-packets each have at most **50 edges within their own sign**, the same count on both sides. There are at most **370 edges between the opposite five-packet banks**. This is a joint constraint on the equality word, complementary to the [one-sign cycle Gram](https://github.com/eliottcassidy2000/math/blob/b5e18a762bf5725b0e0972831d57a312e0722dec/research/moore57-support90-packet-gram-local-cycle-fingerprints.md), not an exclusion of the equality word.

## Keep the common outside sites

Write P,M for the positive and negative five-packets, R for the 2,025 two-packets, and Z for the 955 zero-packets. Write s(x) for the degree of a five-packet within its own sign's bank. The exact signed equation makes its degree into the opposite bank s(x)+3. Each R or Z site has the same number p(x) of P and M neighbors, again by the signed equation.

For x in P, count two-step paths to the positive support. There must be 40, since five of the 45 support sites are adjacent to x and all the others have a unique two-step path to x. Ten paths run through those five support neighbors (two along their support cycles per neighbor). Each neighbor in P supplies five more, and each neighbor in R supplies one. Thus deg_R(x)=30−5s(x). Its degree equation gives deg_Z(x)=19+3s(x). Both formulas also hold for M by exchanging signs. The total cross degree gives Σ_P s=Σ_M s=t, an even integer since each equals twice the number of within-bank edges. In particular
```
sum_R p = 2700−5t,     sum_Z p = 1710+3t.
```

There is also a marked matrix check. Let N_P be incidence of positive support sites with P, and D the adjacency from P to M. Identify R with the pairs of positive and negative support sites, via the unique two-packet on each pair. Let L be the incidence from positive support to R (its row indicator in this grid), and B adjacency from R to M. Then
`N_P D + L B = J`.
Indeed a positive support site and a negative five-packet are nonadjacent and share a unique intermediate vertex, which can only be in P or R. The sign-reversed formula holds on the same grid. Therefore a column of D selects disjoint positive five-subsets, and the uncovered positive addresses are exactly the named rows of the M packet's R neighbors; the same holds on the other sign's columns. The second-moment bound below forgets those masks only after identifying the common outside sites.

## Joint second moment and frontier

There are 90²=8100 P–M pairs. Paths through support are impossible because a support vertex can touch five-packets of its own sign only. Direct edges contribute t+270. Intermediates in P∪M contribute Σ s(x)(s(x)+3), and intermediates in R∪Z contribute Σ p(x)². Hence exactly
```
sum_(P∪M) s² + sum_(R∪Z) p² + 7t = 7830.
```
For a fixed integer total a across b sites the least sum of squares is b q²+(2q+1)(a mod b), q=floor(a/b), by moving a unit from any entry at least two above another. Apply this independently to each bank. The exact integer scan leaves only even 0≤t≤100. It follows that there are at most 50 internal edges on each sign and t+270≤370 cross edges.

At the boundary t=100 the slack over balanced moments is exactly 20. In fact
```
sum_(P∪M) (s−1)(s−2) + sum_R (p−1)(p−2)
                       + sum_Z (p−2)(p−3) = 20.
```
Every nonzero term is at least two, so all but at most ten sites across these four banks have their indicated two consecutive degrees. This is a filter for candidate assignments, not a claim that t=100 is realizable.

```js
const M=(a,b)=>{const q=Math.floor(a/b);return b*q*q+(a%b)*(2*q+1);};
const good=[];
for(let t=0;t<=540;t+=2){
  const x=2*M(t,90)+M(2700-5*t,2025)+M(1710+3*t,955)+7*t;
  if(x<=7830)good.push(t);
  if(t===100&&7830-x!==20)throw Error(x);
}
if(good.length!==51||good.at(-1)!==100)throw Error(JSON.stringify(good));
```
