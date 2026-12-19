# Pinned-star valuation loss is a length-limited Huffman problem

Let the cut carrier be a star whose k≥2 leaves carry one required
unit each and have positive edge weights w_i. The unmarked center
can hold any surplus. Total mass is P=p^a and each leaf pays its
edge weight once per charged p-adic layer, as in the
[pinned-tree model](https://github.com/eliottcassidy2000/math/blob/59399409c1cdff3c9080ad18d4440c8894b1ae9b/research/weil-wired-prime-power-steiner-layers-and-star-law.md).
Assume k≤P.

**Exact dictionary.** The optimal loss is the weighted length of
an optimal p-ary prefix code with maximum word length a. Define
d=ceil((k−1)/(p−1)). If a≥d, there is always an optimum using at most
d valuation layers, so ordinary p-ary Huffman suffices. For each
p and k this depth guarantee is sharp over positive edge weights
whenever a≥d. In particular the first number of star leaves that
can force d layers is (d−1)(p−1)+2 (for d≥1).

## Direct proof of the dictionary

Let x_i be the mass at leaf i. Since every leaf is positive and
there are at least two, 0<x_i<P. Its number of charged layers
is l_i=a−v_p(x_i), between 1 and a. Replace x_i by p^(a−l_i)
and put the difference at the center. This changes no leaf
valuation and reduces the budget spent on the leaves. Conversely any
integers 1≤l_i≤a with sum_i p^(−l_i)≤1 are realized by using those
least masses and assigning the remainder to the center. Thus this
is exactly the Kraft constraint, not merely a bound on it. For
sufficiency in prefix language, place words in increasing length;
at depth l_i, previously placed words block an integer number of
slots and the Kraft inequality leaves at least one slot for the
new word. The value is sum_i w_i l_i. The ordinary algorithm is
[Huffman's minimum-redundancy construction](https://web.stanford.edu/class/ee398a/handouts/papers/Huffman%20-%20Min%20Redundancy%20Codes%20-%20IRE52.pdf).

## Why the universal maximum optimal depth is d

Use an unrestricted optimum with the fewest internal trie vertices
and then the fewest nonfull vertices. There cannot be a unary vertex
because contracting it would strictly improve the positive weighted
length. If a vacant child slot is shallower than a deepest word,
move that deepest word to it and improve the objective. Thus only
parents of deepest words can be nonfull. If two such parents are
nonfull, repack their leaves at the same depth until one parent
is packed full or the other becomes empty. This either reduces the
number of internal vertices or reduces the number of nonfull ones,
without changing the objective. Therefore all internal vertices
are full except possibly a single vertex with degree at least two.
Counting children gives k−1=(p−1)I−h, where I is the number of
internal vertices and 0≤h≤p−2 is the number of missing children.
Hence I=d, and maximum word length is at most I. This proof also
shows why a bound logarithmic in k cannot hold for arbitrary
positive weights when looking for an optimum.

## Weights forcing depth d at every count

For d=1 all leaves pay at least one layer. For d≥2 write
k=(d−1)(p−1)+1+r with 1≤r≤p−1. At each depth j=1,…,d−2
give p−1 leaves a very heavy common tier weight W_j, with
W_j strictly more than d times the sum of the weights on all
later leaves. Give the remaining p+r leaves weight 1.
A feasible benchmark takes the tier lengths j, then assigns
length d−1 to p−1 of the last p+r leaves and length d to the
remaining r+1. Its Kraft sum is at most one.

In any optimum the first tier must have every length exactly
one, since a single extra layer costs more than all later leaves
cost in the benchmark. Inductively, after fixing tiers through
j−1 the remaining Kraft budget is p^(−(j−1)). A leaf of length
j−1 would exhaust it and leave no room for other positive
leaves, so each length is at least j. The same weight comparison
forces every leaf in tier j to attain j. Finally the p+r leaves
share budget p^(−(d−2)); only p words of length at most d−1
could fit. Thus some leaf must use d layers. The unrestricted
upper bound is attained as an exact forced depth.

For d=3 and r=1, this is the
[2p-mark third-layer star](https://github.com/eliottcassidy2000/math/blob/994d86fda89dd2a4f9fe9f17cd0a2338d6482335/research/moonshine-pinned-tree-sharp-two-layer-mark-cutoff.md).
The codewords label masses, not the physical spokes: the
physical graph stays a star while the optimal prefix trie can
have a long spine. Arbitrary internal marked vertices, pins of
larger multiplicity, or prices that vary independently by layer
are not covered by this Kraft reduction.

## Replay

Direct Kraft enumeration agrees with ordinary Huffman in 360
weighted cases and verifies the forced-depth construction in 18
cases (p=2,3,5 and 2≤k≤7).

```js
function check(p,a,w){
 const P=p**a, jobs=w.length;let best=Infinity,depth=Infinity;
 function walk(i,mass,cost,L){
  if(cost>best||mass>P)return;
  if(i===jobs){if(cost<best){best=cost;depth=L;}else depth=Math.min(depth,L);return;}
  for(let j=1;j<=a;j++)walk(i+1,mass+p**(a-j),cost+j*w[i],Math.max(L,j));
 }
 walk(0,0,0,0); return [best,depth];
}
function huff(p,w){
 const queue=w.slice();while((queue.length-1)%(p-1))queue.push(0);
 let s=0;while(queue.length>1){queue.sort((a,b)=>a-b);
 const x=queue.splice(0,p).reduce((a,b)=>a+b,0);s+=x;queue.push(x);}
 return s;
}
let ordinary=0,sharp=0;
for(const p of [2,3,5])for(let k=2;k<=7;k++){
 const d=Math.ceil((k-1)/(p-1)),a=d;
 for(let t=0;t<20;t++){
 const w=Array.from({length:k},(_,i)=>1+((i*i+17*t+3*i*t)%31));
 const [b,l]=check(p,a,w);
 if(b!==huff(p,w)||l>d)throw Error("Huffman");
 ordinary++;
 }
 const w=Array(k).fill(1),base=(d+1)*k+1;
 for(let j=1;j<=d-2;j++)for(let i=(j-1)*(p-1);i<j*(p-1);i++)w[i]=base**(d-1-j);
 if(check(p,a,w)[1]!==d)throw Error("depth");
 sharp++;
}
console.log(ordinary,sharp);
```
