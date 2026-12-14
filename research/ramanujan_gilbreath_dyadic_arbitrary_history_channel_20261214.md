# A dyadic Gilbreath cut is a product noise channel

Consider iid inputs in {0,1,2}, with fair raw parity and divided-bit bias q=P(X=2 | X even) strictly between 0 and 1, not 1/2. Observe the absolute-difference left edge in order. This prices arbitrary output histories, not only zero runs, and makes no assertion about prime gaps.

**Exact cut.** At a dyadic cut P (observe times 0 through P−1), for a forecast of H≤P readings the all-history ordinary rank is exactly **2^H**, although there are **2^H+1 distinct laws**. This is a lower bound on hidden states even with time-dependent transitions. In particular 16 past and 16 future readings give rank 65,536, rather than the linear bound obtained from the zero-run family alone.

## Tensor calculation

Before the first raw 1, all readings are 0 or 2 and their halved values are the binary Pascal transform of the original halved bits. The first raw 1 appears at the edge at its index, since it is the only odd input in its cone and its coefficient is one. Afterward the cap-two gate excludes height 2 permanently. With fair raw parity, from then on each edge symbol is a fresh fair bit given the entire earlier history, since its parity injects a new fair raw bit with coefficient one. This uses the [maximum-symbol cone lemma](https://github.com/eliottcassidy2000/abstract-structures/commit/90ad63ed54a83c21fe30e900de4178decedf39a8).

Every all-even past of length P uniquely decodes to a raw halved word a. If the first H future raw inputs are even, let b be their halved word, iid Bernoulli(q). Lucas' rule splits row P+t, 0≤t<H, into two identical supports on the two blocks: a low mask can omit or include the bit P, and no other high bit is available. Thus the halved output is Z_H(a_[0,H) XOR b) with Z_H the invertible triangular Pascal transform. The future all-even event depends only on the future raw parities, has probability 2^−H, and is exactly the event that those H output symbols lie in {0,2} (the first 1 remains visible).

Permuting the all-even forecast columns by Z_H inverse leaves 2^−H times the H-fold tensor of [[1−q,q],[q,1−q]]. It is invertible; its character eigenvalues before the common scalar are (1−2q)^j of multiplicity binomial(H,j).

## Regrouping by first 1: why the dead forecast adds no rank

Represent a live forecast by the law of its hypothetical H even readings, then independently stop that even word at a geometric first odd index, insert a 1 at that index, and append fair bits. This is a common linear stochastic map, with an invertible scaled copy of its input on the all-even columns. The dead forecast comes from the hypothetical all-zero word under exactly the same map: at each position it stays zero until the first fair 1, then continues with fair bits. So it does not raise rank. It is, however, a genuinely different law from each live forecast because q gives full support to their hypothetical words. Nothing here proves an extra state for nonnegative HMMs beyond the rank lower bound. A time-dependent exact factor at this single cut with 2^H states is obtained by storing the hypothetical H-word itself as state, then applying the common stochastic map. Such a factorization at one cut is not a global finite-state model.

## Approximation and an exact arbitrary-history KL metric

At *any* cut, for live histories the hypothetical future even word is an invertible unitriangular linear transform L of iid divided bits plus a fixed contribution from the past. L is the same for all histories of that length; each row injects the fresh bit with coefficient one. Apply its inverse to that fixed contribution and call the resulting infinite, locally defined bit sequence w. Stop at J, the first future odd input index, with P(J≥j)=2^−j. The first 1 tells the observer J, and the transformed prefix through J−1 is a product of Bernoulli bits XOR w. The fair suffix has the same law for all histories. Therefore for any two live histories of the same length the **whole-future KL divergence** is exactly
```
(1−2q) log((1−q)/q) · sum_{i : w_i ≠ w'_i} 2^(−i−1).
```
The formula is symmetric on this family. At a dyadic cut the first P coordinates of w are precisely a. The proof decomposes distributions by the first 1 and adds the Bernoulli divergences on each prefix, then sums the nonnegative geometric contributions. For a forecast truncated at H just restrict the sum to i<H.

At any cut, keeping only the first L past-contribution bits (or an already-dead flag) costs 2^L+1 register values. Coupling identical future raw inputs on histories with the same register makes their forecasts identical unless J≥L, hence whole-future TV at most 2^−L. Conversely for dyadic cuts P≥H, all 2^H decoded past words produce forecast laws separated by at least 2^−H |1−2q|: restrict to the event all H future readings are even, invert Pascal, and test one coordinate on which the words differ. If two histories are to share one law within ε, their separation cannot exceed 2ε. Optimizing H gives **Θ_q(1/ε)** deterministic forecast-register values in the worst case over fixed cuts, against Θ(log(1/ε)) for the [zero-run register](https://github.com/eliottcassidy2000/math/commit/94dd76f144f9cb1e4cf8ded7607ecea6c29e4208). The encoder may read the past at the cut; no fixed-state online update rule is asserted.

## Dictionary and replay

[Martin–Odlyzko–Wolfram §3A](https://content.wolfram.com/sw-publications/2020/07/algebraic-properties-cellular-automata.pdf#page=6) write Rule 90 as multiplication by x+x^−1 and expand its t-th power in characteristic two. Reindexing the cone gives the two Pascal blocks here; the new step is keeping every all-even history, not only the zero history. Compare the [Rule 30 finite joint-rank certificate](https://github.com/eliottcassidy2000/math/commit/9c99c493be284a7b5b3895e962bc25838275cb4b), which has no linear block split, and the [sparse named audit](https://github.com/eliottcassidy2000/math/commit/abb879e4ad524547f97b9e569f167ac2573524dd), which prices an input predicate rather than a conditional law. The [zero-run full-future distance series](https://github.com/eliottcassidy2000/math/commit/965a5076d35cd11d45a879f85e50fa0cd8640daa) compares charts at different times; at a fixed cut L is shared, turning the difference into a pure XOR translation.

Replay: 65,812 binary block pairs, 6,651 literal ternary gates, and 278 exact character sums at q=1/4.

```js
// Node.js. Check literal integer triangles and the binary block transform.
const sub=(a,b)=>(a&b)===a;
const arr=n=>Array.from({length:n},(_,i)=>i);
function trace(x){let y=x.slice(), a=[];while(y.length){a.push(y[0]);y=y.slice(1).map((v,i)=>Math.abs(v-y[i]));}return a;}
function zeta(x,H){return arr(H).map(i=>arr(i+1).reduce((a,j)=>a^(sub(j,i)?(x>>j)&1:0),0));}
const num=x=>x.reduce((a,b,i)=>a+(b<<i),0);
const pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
let binary=0,ternary=0,channels=0;
for(const P of [1,2,4,8]){
  for(let a=0;a<1<<P;a++)for(let b=0;b<1<<P;b++){
    const x=arr(P).map(i=>2*((a>>i)&1)).concat(arr(P).map(i=>2*((b>>i)&1)));
    const y=trace(x).slice(P).map(v=>v/2);
    if(num(y)!==num(zeta(a^b,P)))throw Error("integer block");
    binary++;
  }
  // Exact denominators 4^P for q=1/4: check all character sums.
  for(let mask=0;mask<1<<P;mask++){
    let s=0;for(let b=0;b<1<<P;b++)s+=(-1)**pop(mask&b)*3**(P-pop(b));
    if(s!==4**P/2**pop(mask))throw Error("noise mode");
    channels++;
  }
}
for(const P of [1,2,4])for(let k=0;k<3**(2*P);k++){
 const x=arr(2*P).map(i=>Math.floor(k/3**i)%3), j=x.indexOf(1), y=trace(x);
 if(j<0 ? y.includes(1) : (y.indexOf(1)!==j || y.slice(j+1).includes(2)))throw Error("gate");
 ternary++;
}
console.log({binary,ternary,channels});
```
