# The Rule 30 boundary clock cannot spend phase bits in arbitrarily dense bursts

The [fixed finite-seed boundary clock](https://github.com/eliottcassidy2000/math/blob/c1ce711ca33a30fb6fe18f376628256419f386df/research/rule30_fixed_finite_seed_right_boundary_odometer_20261215.md) marks each depth where a dyadic phase bit first becomes visible. For every seed, no three consecutive depths are marked. After the strip period first reaches 4, two adjacent marks cannot be followed by another adjacent pair across just one unmarked depth. Consequently a strip through depth K sees at most **3K/5+O(1)** phase bits, uniformly in the seed, and its period is O(2^(3K/5)). This is an upper bound, not a claim the slope 3/5 is sharp.

## Two little parity sums

In the right-moving frame the updates are x_j(t+1)=x_j(t)+[x_(j−1)(t)∨x_(j−2)(t)], over F₂. If a column is marked, it is complemented after the entire period of the preceding prefix. If column j is marked and that preceding period is P, the parity of the forcing for column j+1 over 2P steps is
```
Σ_(0≤t<P) (1+x_(j−1)(t)).
```
Indeed pair times t and t+P, when x_j is complemented and x_(j−1) unchanged. This gives an exact test for the next mark.

Now suppose j,j+1 are both marked. Put B=x_j, A=x_(j+1), C=x_(j+2). The period before j is P, so B is complemented after P, and A after 2P. The next-mark test just proved, with period 2P and previous column B, says that column j+2 is marked only if P is odd, because B has exactly P ones over 2P steps. In fact P is even for any such pair: the first two depths always have mark word 10, as the rightmost seed bit is 1 and so the second forcing is identically 1. This proves the no-three claim.

Write R(t)=C(t+2P)+C(t). Pairing the update of C at t and t+2P gives
```
R(t+1)+R(t)=1+B(t).
```
Since 2P is even, Σ_(0≤t<2P)R(t) equals the sum of its differences at the even times t<2P, by pairing R(2i)+R(2i+1). B(t+P)=1+B(t), and P is even, so pairing the even times t and t+P gives exactly P/2 mod 2. But Σ R is the parity of the total number of ones of C in 4P steps. If j+3 is marked, the next-mark criterion with preceding period 4P says that j+4 is marked iff this parity is odd. Thus the mark word **11011** forces P≡2 mod 4, and with dyadic P this is precisely P=2. In particular that word is forbidden after the period reaches 4.

## From forbidden words to a rate

Discard the bounded initial part up to the second mark for the density argument as follows: before that mark, however long the prefix, there is at most one 1; the exceptional adjacent pair starting at the second mark adds at most a bounded number of bits. Now consecutive runs of 1s have length one or two. Between a double run and the next double run, count the first double but not the second. If there are no intervening single runs, at least two zeros are required, so the density of ones in that block is at most 1/2. With s≥1 single runs there are at least s+1 zeros, so the density is at most (s+2)/(2s+3)≤3/5. Initial and terminal single runs have density at most 1/2 up to a bounded endpoint contribution. Hence the count is at most 3K/5+O(1) with an absolute constant. In the [nested tournament realization](https://github.com/eliottcassidy2000/math/blob/dfb668282511ae24aef495850f7f0e2a55044b8e/05-knowledge/results/shannon_rule30_nested_odd_tournament_shells_20261211.md), these are the same named phase edges; the statement does not bound unmarked tournament behavior or the unshifted Rule 30 center column.

## Exact finite control

[Wolfram's original Rule 30 notes](https://wolframscience.com/nks/notes-2-1--rule-30/) give the early right-edge periods for the single seed. In that seed the exceptional word 11011 is real: it starts at depth 3, with marks at 3,4,6,7. Exhausting every width-22 boundary prefix gives a maximum period of 4096, not the asymptotic upper envelope. Every finite prefix with rightmost bit 1 is realizable by some finite seed. The replay explores **cycles**, not times: an appended column either joins both initial bit choices into one doubled cycle, or splits into two cycles. Use the last two column histories in full prefix period to find the extension.

```js
let nodes=[{P:1,a:0n,b:1n,w:""}];
for(let j=1;j<=22;j++){
 const next=[];
 for(const {P,a,b,w} of nodes){
  let c=a|b;
  for(let k=1;k<P;k*=2)c^=c<<BigInt(k);
  c<<=1n;
  const f=(c>>BigInt(P))&1n, m=(1n<<BigInt(P))-1n;
  c&=m;
  const v=w+(f?"1":"0");
  if(v.includes("111") || (v.endsWith("11011") && P!==16))
    throw Error(v);
  if(f) next.push({P:2*P,a:b|(b<<BigInt(P)),b:c|((c^m)<<BigInt(P)),w:v});
  else next.push({P,a:b,b:c,w:v},{P,a:b,b:c^m,w:v});
 }
 nodes=next;
}
if(nodes.length!==5304 || Math.max(...nodes.map(o=>o.P))!==4096)throw Error("width 22");
console.log(nodes.length,4096);
```
In the last-line test for the exceptional word, the period just before its final bit is 8 times its starting period P, hence 16.
