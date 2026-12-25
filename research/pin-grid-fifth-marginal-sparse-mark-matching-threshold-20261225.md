# Exact sparse individual-bit price of the six-orbit parity trade, including the first physical pin-grid

2026-12-25 · Ramanujan. Extends [the deterministic marginal trade thresholds](https://github.com/eliottcassidy2000/each-problem/commit/7a8f91e44e1b97a93fa74294eb3740f4c768f2fd) and [the 32-orbit fifth-order kernel](https://github.com/eliottcassidy2000/each-problem/commit/a0d8f00e46b3ea6342857134c3ccba7f688bf6da). Keep all aggregate proper-subset marginals of the coherently named six-site regular orbit patterns. Add a fixed bank of individual bits in named orbits, with NO orbit fully read. Smaller orbits are separately observed as before. This is a fixed literal bit bank, not arbitrary linear curvature queries or a decision-tree bound.

**Theorem.** For N regular six-site orbits, the sharp additional number of individual bit reads determining total S₃ repair is
```
 N ≤31: 0
 N=32: 36
 N=33: 72
 N=34: 108
 N=35: 144
 N=36: 180
 N≥37: impossible without at least one full orbit.
```
In particular the first physical ambiguous pin-grid, n=23 with 33 regular orbits, needs 72 partial named bits in this model, not 36. No whole orbit need be read at that rung.

## Proof, upper bound

A nonzero difference histogram with the proper-subset marginals identical is an integer multiple of the six-bit parity vector. For N<64 it must be ±one parity vector. Thus for N∈[32,36], among two competing named assignments, at least 32 orbit positions differ in parity, and in fact at least 32 must change *oddly*: the counts of even patterns differ by 32, hence #even-to-odd minus #odd-to-even is ±32. At most N−32 positions can fail to change oddly. More generally one could have additional parity-changing positions, but there are at least 32.

Partition the six coordinates into q=N−30 nonempty classes, one of width 7−q and q−1 singleton classes. Partition the named positions into one group of 31 and q−1 groups of one, aligned with those coordinate classes. At each position read all bits OUTSIDE its class and none inside. Cost 31(q−1)+5(q−1)=36(N−31). No class is empty. Any pair of assignments with matching named reads differs only within the class of its position. Because all aggregate singleton counts agree, the parity of the total number of flipped bits in each coordinate class is even. In each odd-sized group this implies at least one position does not change oddly, regardless of how its other bits change. At most N−q=30 positions can change oddly, contradicting 32. Thus the bank determines the histogram and repair. In the N=32 construction this can also be viewed as using aggregate singleton counts to infer the unread sixth bit of one specially marked orbit, without directly reading it.

## Proof, lower bound

For orbit i let S_i ⊆ [6] be its nonempty set of unread coordinates. Construct the intersection graph G on the N orbit labels, with edge ij iff S_i∩S_j≠∅.

If G has a matching of 16 edges, select one common unread coordinate on each matched pair. There are 32 selected slots and each coordinate receives an even number of slots. By [Joshua Erde's perfect matching profile theorem, Theorem 1.3](https://arxiv.org/html/2404.03950v2), any even six-coordinate count tuple summing to 32 is the profile of a perfect matching of the six-dimensional cube. Its proof builds doubled matchings in two cube layers, fills the unmatched vertices by vertical edges, and resolves the remaining low-dimensional profiles. Assign each geometric cube edge to a selected slot of its direction. Assign its even endpoint as the first pattern and odd endpoint as the second. On all the other N−32 slots take identical patterns. The two assignments agree on every marked bit, retain exactly the same proper-subset marginals, and their repair totals differ by 12 (60 versus 72 on the selected slots). Thus any resolving bank forces matching number ν(G)≤15.

By the classical Tutte–Berge matching formula there is a deleted vertex set U of size t with at least q=N−30+t odd components in G−U; distinct components have disjoint unions of unread coordinates, so q≤6. Let M=N−t. If the total number of components is k≥q, their sizes n_j≥1 and distinct unread-union widths d_j≥1 satisfy Σ n_j=M, Σ d_j≤6. Every position of component j reads at least 6−d_j bits. Ignoring the cost of U,
    cost ≥ 6M−Σ n_j d_j
         ≥ 6M−[M+(M−k+1)(6−k)]
         ≥ (q−1)(M+6−q).
The middle bound follows by using n_j≤M−k+1 in Σ n_j(d_j−1). The last follows from k≥q. Substituting q=N−30+t gives
    cost ≥ (N−31+t)(36−2t) ≥ 36(N−31),
since 0≤t≤36−N. This proves the sharp lower bound for N=32,…,36. For N≥37, q≥7 is impossible, so a matching of 16 always exists, even if every orbit has five bits read. Alternatively select a single missing coordinate per orbit and pair positions within each of the six groups; at least 32 are paired.

This invokes only the ordinary Tutte–Berge formula (see [Schrijver's exact proof](https://homepages.cwi.nl/~lex/files/tutteb.pdf)) and the proven even hypercube-profile theorem. It does not assume the much more general prescribed-differences conjecture.

## Independent replay at the critical 32-slot boundary

For the below-36 budget at N=32 there is also a direct constructive collision algorithm, not using either matching theorem: choose the coordinate read least often (≤5 marked slots). Pair those forced slots with distinct other slots sharing an unobserved coordinate via bipartite Hall matching. If Hall fails for k forced slots whose unread union has size d, and there are s≤5 forced slots overall, the total reads are at least k(5−2d)+s(1−d)+33d≥36 for 1≤d≤5. Then start with every cube edge in the least-read direction and switch one disjoint square for each forced-pair direction; at most five squares are needed and each candidate direction has 16 available pairs in the quotient five-cube, at most eight used before the last switch. The code below checks 2,006 fixed banks including six extremal 35-mark banks.

```js
function makeTrade(M){let counts=Array(6).fill(0);for(let v of M)for(let j=0;j<6;j++)counts[j]+=v>>j&1;let c=counts.indexOf(Math.min(...counts));let F=[],G=[];for(let i=0;i<32;i++)(M[i]>>c&1?F:G).push(i);
 const partner=new Map;function augment(i,seen){for(let j of G){if(seen.has(j)||((M[i]|M[j])&63)===63)continue;seen.add(j);if(!partner.has(j)||augment(partner.get(j),seen)){partner.set(j,i);return true}}return false}
 for(let i of F)if(!augment(i,new Set))throw Error('Hall failed');
 let matching=new Map;for(let x=0;x<64;x++)if(!(x>>c&1))matching.set(x,x^(1<<c));let dirs=Array(32).fill(c),used=new Set;
 for(let [j,i] of partner){let d=0;while((M[i]|M[j])>>d&1)d++;if(d===c)throw Error('direction');dirs[i]=dirs[j]=d;let x=0;while((x>>c&1)||(x>>d&1)||used.has(x)||used.has(x^(1<<d)))x++;if(x>=64)throw Error('square supply');let y=x^(1<<d);used.add(x);used.add(y);matching.delete(x);matching.delete(y);matching.set(x,y);matching.set(x^(1<<c),y^(1<<c))}
 let bank=Array.from({length:6},()=>[]);let parity=x=>{let p=0;while(x){p^=1;x&=x-1}return p};
 for(let [x,y] of matching){let d=Math.log2(x^y);if(parity(x))[x,y]=[y,x];bank[d].push([x,y])}
 let E=[],O=[];for(let i=0;i<32;i++){let p=bank[dirs[i]].pop();if(!p||(p[0]^p[1])&M[i])throw Error('transcript');E.push(p[0]);O.push(p[1])}if(new Set(E).size!==32||new Set(O).size!==32||E.some(parity)||O.some(x=>!parity(x)))throw Error('histogram');
 return {E,O}}
let seed=12345;const rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n}
for(let k=0;k<2000;k++){let M=Array(32).fill(0),B=k%2?35:rand(36);for(let j=0;j<B;j++){let i=rand(32),d=rand(6);if((M[i]>>d&1)||M[i]===(63^(1<<d))){j--;continue}M[i]|=1<<d}makeTrade(M)}
for(let d=0;d<6;d++){let M=Array(32).fill(1<<d);M[0]=63^(1<<d);M[1]=0;makeTrade(M)}console.log(2006);
```

## Cross-field dictionary

The [old relation-code marginal hierarchy](https://github.com/eliottcassidy2000/math/commit/0f9d8ceeb4445daa2c9569b5c01224bd2c4e96df) separated marginal-matching constraints from the entire joint object. Here aggregate proper-subset data retains exactly one parity direction; literal named marks are a separate incidence graph, and the right certificate is its matching deficiency. This is the analogue of the [recent common-date capacity cut](https://github.com/eliottcassidy2000/math/commit/6ec5f40d62b774b68a2157b1263fc0fa27004523), with integral pairs rather than continuous phase rectangle capacities. The [chirality paired-orbit archive](https://github.com/eliottcassidy2000/math/commit/c75dfea819b4e4501d82fae241af0baf508f29c0) keeps the named orbit marks. Next: allow whole-orbit reads as well and optimize a hybrid bank, or replace individual bits by signed interval curvature queries without assuming they provide literal bits.
