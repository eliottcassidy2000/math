# Exact finite-sign fibers above a two-level Gilbreath row

Write (D x_i=|x_{i+1}-x_i|). A depth-(d) sign board records `sign((D^j x)_(i+1)−(D^j x)_i)` for (0≤j<d), including ties. The input row is numbered 0. The result is about any finite two-level row or any infinite one-sided two-level row, not a hypothesis on all prime gaps.

## Exact fiber, and the sharp observation depth

Let (a_i) take values in ({u,v}), (u<v). List its transition positions (i_1<i_2<…) (a transition at (i) is between entries (i,i+1)). Connect successive positions precisely when they differ by at most (d-1). For any real row (b) of the same size, it has the same depth-(d) signs **if and only if**:

1. Every input first-difference sign agrees, including its zeros.
2. The positive magnitudes (|b_{i+1}-b_i|) at transitions are constant on these connected components.

Thus the entire fiber is parametrized by a free (b_0) and one positive magnitude per component. Nonnegativity of (b), if imposed, just adds the inequalities for the reconstructed entries. For integer rows congruent to (a) modulo (M) the parameters independently satisfy (b_0≡a_0) and each magnitude (≡v-u) modulo (M), before any extra nonnegativity or outside arithmetic constraints.

**Necessity.** The first signs give exactly the pulse support of (Db). If successive pulses start at (i<j), entries (i+1,…,j-1) in (Db) are zero. In row (D^{j-i}b), the two entries at (i,i+1) are exactly the original endpoint heights in `Db`: the corresponding cones contain only one pulse each, at the extreme edge, where its height survives every fold. The corresponding comparison on (a) is a tie, so the pulse heights agree if fold (j-i+1) has been read.

**Sufficiency.** For any comparison used at fold (r≥2), its input cone in row 1 spans (r) consecutive sites (index diameter (r-1)). Any pulses it sees belong to the same component: consecutive pulse spacings in that interval are all (≤r-1≤d-1). Over this cone (Db) is therefore a positive multiple of (Da), or both vanish. Absolute differences are positively homogeneous, so the comparison agrees. Input signs were already required. This argument is local even on an infinite row.

In particular, for a finite nonconstant row the least depth forcing just one global scale is (1+\max(i_{j+1}-i_j)) if there are at least two transitions, and 1 otherwise. The bound is exact: assign different positive scales to two components, then integrate the signed first differences. One therefore needs only the initial signs and a **path of named ties**, one per adjacent pulse pair, to impose global scale; every one of these equalities is independent in the transition coordinates. For infinite full boards every finite successive spacing is observed, hence (b=\lambda a+c) with (\lambda>0); a constant row instead forces (b) constant. One can apply the theorem to any later two-level row using the signs above that row. Inverting to earlier rows requires their sign rows and one left entry per earlier row: `x_(i+1)=x_i + sign(x_(i+1)−x_i) D x_i`.

## Prime wheel through 11: no alternative shape inside the binary-curvature family

Take increasing positive-integer tapes starting (2,3,5), each excluding composite multiples of (3,5,7,11), with the same full comparison signs and entrywise congruence modulo a multiple of 11. Suppose the even gaps (g) of the first tape, starting at (3→5), satisfy `|g_(i+1)−g_i|≤2` everywhere. Then **the two tapes are identical**, without a cap assumption on the second tape.

Indeed the row (Dg) has the two levels 0 and 2. Equivalently, the finite/full theorem applied to the pulse row, together with the first signs of (g), forces every *nonzero* second-tape gap increment to have the same magnitude (2H), and the signs of those increments agree. This also follows directly by the consecutive-pulse tie argument; zero locations are already marked by the signs of (g), so there is no additive offset in the pulse heights. The first tape must continue (5→7→11): the gaps allowed after 2 are 2 and 4, and the skipped alternatives would yield 9. Its signs force the other tape to continue (5→7→7+(2+2H)). That next label is congruent to 11 modulo 11 and is larger than 7; the wheel forces it to be 11, so (H=1). Signed integration starting from the shared gap 2 then gives every gap. This proves that affine stretching is **forced**, not merely one choice, for this wheel obstruction. The true consecutive-prime gap tape exits the binary-curvature class already at (23→29→31), where the gaps are 6 and 2. No statement about the conjectured wall for actual primes follows.

## Archive and replay

The mechanism refines the [archived wheel-through-7 construction](https://github.com/eliottcassidy2000/math/blob/ea673986aa16dcdb55ff5e93707632e8b3edf0b0/research/gilbreath_full_sign_alias_through_seven_sharp_walk_cap.md) (existence by scaling) and the [sharp-cap classification](https://github.com/eliottcassidy2000/math/blob/28430963a3ecd2bf81e369d5f00fa64ff5982d59/research/gilbreath_sharp_cap_binary_alias_classification_prime_prefix_20261215.md) (rigidity at a particular cap), through the [atlas distinction between exact and noisy traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md). The path of named constraints is different from the [rank of overlapping Pascal marks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md), which works with quadratic readouts and parity. Here the equality constraints on positive amplitudes are visible without reducing modulo anything.

Exhaustive check: 1,455,168 pairs of board comparisons against the component criterion (every binary template and every 0..3 candidate of lengths 2..6, all nonempty depths).

```js
function signs(a,d){let out=[];while(a.length>1&&d--){let b=a.slice(1).map((x,j)=>x-a[j]);out.push(b.map(Math.sign).join(","));a=b.map(Math.abs);}return out.join(";");}
function candidate(a,b,d){let prev=-1,h=0;for(let i=0;i<a.length-1;i++){let x=a[i+1]-a[i],y=b[i+1]-b[i];if(Math.sign(x)!==Math.sign(y)) return false;if(x){if(i-prev<d&&prev>=0&&h!==Math.abs(y))return false;prev=i;h=Math.abs(y);}}return true;}
let count=0, full=0;for(let n=2;n<=6;n++){let words=Array.from({length:4**n},(_,t)=>Array.from({length:n},(_,j)=>(t>>>(2*j))&3));for(let t=0;t<2**n;t++){let a=Array.from({length:n},(_,j)=>(t>>>j)&1);for(let d=1;d<n;d++){let s=signs(a,d);for(let b of words){count++;if((signs(b,d)===s)!==candidate(a,b,d))throw Error("mismatch");if(d===n-1&&signs(b,d)===s)full++;}}}}console.log({count,full});
```
