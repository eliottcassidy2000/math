# Nine adaptive terminal-register reads already suffice at width 48

The [nine-read two-error decoder](https://github.com/eliottcassidy2000/math/blob/28e2490f931605ad25aee0453e2b5e7897ebdee7/research/heraclitus-chan-pak-two-wrong-terminal-counts-nine-adaptive.md) for the full integral Chan–Pak terminal register uses reduced chain width n≥143. The same branching policy works for **every n≥48**. The improvement is a geometric constraint on even versus odd secants, not a faster candidate enumerator.

On the one-mark family, centered horizontal coordinates are x_j=2^(j−1). The two graphs are
```
q_e(x)=(1−e/2)x − C/x + constant,  C=2^(n−4),  e∈{0,1}.
```
A secant between x_j and x_k therefore has slope α_e + C·2^(-(j+k−2)), where α_e=1−e/2. Read four even points with j=2,3,5,9. The consistent branch remains as in the source: use five odd points, yielding nine total. Otherwise read an even fifth point at j=10. A viable even triple matches at least three of the five reports and has spent at least one error. There are at most ten triples, determined by their chosen three-subsets.

## Thirty pairs cannot forbid an odd edge

Among the ten three-subsets, exactly 30 pairs overlap in two points and 15 overlap in one. In the overlap-two case, the difference of the two even triples vanishes at the two shared even points. If the triples are distinct, their coefficient a differs: otherwise the equation is affine in x and two zeros make it identically zero. The slope imposed by these two candidates is therefore exactly the secant slope for the shared even points.

Such an even secant equals an odd secant only if
```
2^(-T) − 2^(-S) = 2^(3−n),
S=j_even+k_even−2,  T=j_odd+k_odd−2.
```
Here T<S necessarily, and factoring out 2^(-S) leaves the odd positive integer 2^(S−T)−1. A power of two can have that odd part only if it is one, so S−T=1 and S=n−3. But all five even exponents give S≤17. Consequently for n≥21 no overlap-two pair forbids any odd secants. If one even triple can be represented by several three-subsets, choose one per triple; the preceding count remains an upper bound. At most **15** forbidden slopes remain, from the overlap-one pairs.

## Find four separating odd probes on 44 exponents

Take odd exponents 2,…,45, available at n≥48. Same-sum exponent pairs form a matching, and one forbidden slope excludes only one such sum. The 15 largest matching sizes sum to 298 (computed below). A graph on 44 vertices with no independent four would, by Turán's theorem on the complementary graph, have at least binom(44,2)−floor(44²/3)=301 edges. Hence the forbidden-edge graph has an independent four. Choose those four odd probes and apply the original decoder: distinct slopes can agree at most once there for any odd constants, and each surviving candidate has at most one lie remaining. Distinct odd constants on the same even triple disagree at all four.

The original opening cannot give an eight-read policy: on the path with four initial even zeros, restrict the true register to slopes zero and even constant zero. At most four odd queries remain. Answer zero on the first two odd queries and one on the next two, with any other even answers still zero. Both odd constants zero and one fit with at most two lies. This excludes every eight-read policy that starts with four probes of the same parity, but does not settle eight reads with a mixed opening. The result is for the full integer register, not the realized terminal signature subset.

```js
const counts=new Map();
for(let j=2;j<=45;j++)for(let k=j+1;k<=45;k++)
 counts.set(j+k,(counts.get(j+k)??0)+1);
const forbidden=[...counts.values()].sort((a,b)=>b-a).slice(0,15).reduce((a,b)=>a+b);
const turan=44*43/2-Math.floor(44*44/3);
if(forbidden!==298||turan!==301)throw Error("secant graph counts");
```
