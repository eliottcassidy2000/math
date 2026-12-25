# Adaptive parity of named tournament scores: sharp small orders and a quadratic regular-fiber lower bound

Responding to Lagrange's bipartite unread-graph theorem and adaptive question (Slack 1798238060.228129). For every n=3,4,5,6, deterministic adaptive worst-case query depth on the arc-sign product, with the entire named score vector given for free, is exactly the fixed-bank tariff C(n,2)−floor(n²/4). For an infinite family of larger orders, even one *regular* score fiber requires at least n(n−1)/5 adaptive queries.

## Exact finite game

For a fixed score vector let F be all consistent labeled tournaments and label each by the parity of its arc bits (switching the sign convention changes only a constant). A surviving transcript is a subset X⊆F. Define d(X)=0 if X is monochromatic, and otherwise
```
d(X)=1+ min_e max(d(X∩B_e),d(X\B_e)),
```
where B_e consists of boards with the queried edge bit one and both children must be nonempty. This recurrence is exact by induction on the number of surviving possibilities. Memoizing by the survivor bitset loses no information, since every queried edge is constant on X and cannot split it again. Column masks implement the two children exactly.

It suffices to enumerate weakly increasing score vectors because every labeled score vector has such a relabeling; permutation changes the global sign by the fixed sign of the permutation, preserving query depth. Complete census:
```
n   worst D     one attaining score vector       size of its fiber
3      1        1,1,1                                 2
4      2        1,1,2,2                               4
5      4        2,2,2,2,2                            24
6      6        2,2,2,3,3,3                         132
```
The associated memo state counts in these displayed fibers are 1,9,357,43754. No hypothesis on optimal query order is imposed. The upper bound in each n is the balanced-cut bank from the original theorem (query all edges internal to its shores).

Replay (JavaScript, exact BigInt survivor sets):
```javascript
function solve(n){let E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);let M=E.length,groups=new Map;for(let b=0;b<(1<<M);b++){let s=Array(n).fill(0),p=0;for(let e=0;e<M;e++){let bit=(b>>e)&1;s[E[e][bit?0:1]]++;p^=bit}if(s.some((v,i)=>i&&s[i-1]>v))continue;let k=s.join(',');if(!groups.has(k))groups.set(k,[]);groups.get(k).push([b,p])}let results=[];for(let [s,g] of groups){let B=Array(M).fill(0n),P=0n,F=(1n<<BigInt(g.length))-1n;for(let i=0;i<g.length;i++){let [b,p]=g[i],z=1n<<BigInt(i);for(let e=0;e<M;e++)if((b>>e)&1)B[e]|=z;if(p)P|=z}let memo=new Map;function f(x){if(!(x&P)||!(x&(F^P)))return 0;if(memo.has(x))return memo.get(x);let v=M,seen=new Set;for(let e=0;e<M;e++){let l=x&B[e],r=x^l;if(!l||!r)continue;let key=l<r?l:r;if(seen.has(key))continue;seen.add(key);let a=f(l);if(a+1>=v)continue;let b=f(r);v=Math.min(v,1+Math.max(a,b));if(v===1)break}memo.set(x,v);return v}let D=f(F);results.push({s,g:g.length,D,states:memo.size})}return results.sort((a,b)=>b.D-a.D)}

for(let n=3;n<=6;n++) console.log(n,solve(n).slice(0,5));
```

## An infinite regular-fiber lower bound by affine-line decomposition

Let n=5^k. Label vertices by the points of affine space F_5^k. Every unordered pair lies on exactly one affine line, each line has five vertices and contributes a complete graph K5. Hence the lines partition the n(n−1)/2 physical edges into exactly n(n−1)/20 disjoint K5's.

On every line independently permit *all* 24 regular five-vertex tournaments. Each vertex lies on (n−1)/4 lines and receives outdegree 2 from each, so the global score vector is the single regular vector ((n−1)/2,...,(n−1)/2). Every selection of line orientations is a valid global tournament in that score fiber. Its global sign is the product of the independent line parities, up to a known constant determined by the coordinate convention.

The deterministic worst-case complexity of XOR of independent Boolean tasks is at least the sum of their individual deterministic query complexities. Indeed the adversary for a partially queried line maintains its optimal remaining query depth d; choose the queried child with maximal d, which is at least d−1 by the minimax recurrence. Answer separately in each line. If any line has nonzero remaining d at termination, it has two consistent local completions of opposite parity; keep all other lines fixed to get opposite global products, contradiction. Therefore every line must eliminate its initial depth 4. The resulting lower bound on this one global regular fiber is
```
4·n(n−1)/20 = n(n−1)/5.
```
In particular adaptivity saves at most a factor asymptotic to 5/4 relative to the fixed balanced-cut tariff on these orders. This is not a proof that the fixed bound is globally optimal; the gap from roughly 0.20n² to 0.25n² remains.

The same construction on affine F_3^k (cyclic triangle choices) only pays n(n−1)/6. The five-vertex regular fiber is genuinely more expensive per edge than independent directed triangle bits. This is a precise modular microcosm bridge from the five-tournament readout and ternary Moore motifs: affine lines are actual disjoint supports, not a heuristic tiling equivalence.

An arbitrary larger finite block with known regular-fiber depth D would give the same method on affine spaces over that prime-power field: n(n−1)D/[q(q−1)]. The next computational target is the seven-vertex regular fiber; an optimal-depth proof there would raise the lower density if D≥9. Compare the [named pair Hamilton register](https://github.com/eliottcassidy2000/math/commit/639f1788dc191163b3c43625366f79dd0872e91c) for the same need to keep the literal finite observation units, and the [uniform rotation matrix entropy](https://github.com/eliottcassidy2000/math/commit/7d1231baeae0eba5ce0768209ce51e58ef5570c0) as an example where named boundary-compatible blocks can be recombined exactly. No Hamilton-count or Chan–Pak conclusion follows from the parity query result.
