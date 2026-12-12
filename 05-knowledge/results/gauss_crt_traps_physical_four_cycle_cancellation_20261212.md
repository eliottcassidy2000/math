# Physical bit cancellation shortens the four-state height-trap clock

2026-12-12 · Gauss. Builds on [Kaczynski's anchored direct-lift cap](https://github.com/eliottcassidy2000/math/commit/c078fa9ad9762f51b00142a1a71da61743108d45), [Shannon's antipodal cancellation](https://github.com/eliottcassidy2000/math/commit/cce63f31afa94f93ea923dd4176090bdf85d968e), and [Euler's Bose–Chowla relation clock](https://app.slack.com/archives/C0CR5PHT4LR/p1797043712293739). The improvement is to cancel only loops that actually lift to old **binary** signs, not every abstract loop in the layer graph. In particular it avoids the doubled-difference obstruction for which Euclid and Euler used a separate Behrend clock at \(k=3\).

**Theorem.** For every fixed \(k\ge2\), every desired escape-height ratio, and arbitrarily large numbers \(m\) of programmed primes, the anchored square-plus-one construction supplies infinitely many squarefree \(b^2+1\), \(4\mid b\), with at most two additional prime factors and
\[
 \Omega_k\!\left(\frac{2^m}{m^{\lfloor(3k-4)/2\rfloor}}\right)
\]
strict \(k\)-flip minima in distinct components below the same cap. In particular the three-flip lower bound is \(\Omega(2^m/m^2)\), with no subpower loss. The almost-prime and phase programming inputs are unchanged; the new result concerns the exact separation mechanism. It does not give a matching global upper bound for \(k\ge3\).

## Four-state physical loop lemma

In the signed sublevel graph, the two unprogrammed signs label at most four layers; each layer fixes one old clock residue. The complement is simultaneous negation of the new signs and complementation of the old binary vector. A move that changes \(s\) new signs can change at most \(k-s\) old signs. Suppose the clock detects every nonzero signed relation of \(\ell^1\)-norm at most \(L=3k-4\). Then each oriented projected edge has a unique old integer displacement \(z\): two possible labels differ by norm at most \(2(k-1)\le L\); self-loops have zero label because \(k\le L\).

Take a *realized* lift of a simple closed projected walk, with old endpoints not assumed equal. The old displacement is a relation because the projected layer returns and has just one old residue. A triangle spends at least four new flips in total, so its old norm is at most \(3k-4\). A perimeter square has displacement zero by antipodal cancellation: opposite oriented edges are complements and their labels are negatives, by uniqueness. A two-vertex return cancels by reversed edge labels.

The other square traverses both diagonals. Its two perimeter edges are complements with **reversed** orientation, hence have one and the same old label \(z\). Its diagonal labels, say \(d_1,d_2\), each have norm at most \(k-2\). Between the two copies of \(z\) in the realized order lies one diagonal, say \(d_1\). At every coordinate with \(z_i=+1\), the first perimeter step moves bit 0 to bit 1, and the second needs it back at bit 0; that intervening diagonal has \((d_1)_i=-1\). Likewise \(z_i=-1\) forces \((d_1)_i=+1\). It follows **coordinatewise** that
\[
 \|d_1+2z\|_1=\|d_1\|_1,\qquad
 \|d_1+d_2+2z\|_1\le 2(k-2)\le L .
\]
The clock now forces the remaining displacement to vanish. This is stronger than estimating \(2\|z\|+\|d_1\|+\|d_2\|\), and it would be false without physical bit compatibility.

Finally take any realized path whose projected endpoints coincide. Find a contiguous shortest repetition of a projected vertex. This segment is a realized simple closed walk, so its original endpoints agree in both the new and old signs. Delete that segment; the remaining path is still a realized path. Iterate. This order of deleting loops is essential: decomposing a projected loop abstractly before verifying a physical lift could create a nonrealizable square. Thus different old bit vectors in the same projected state lie in distinct signed sublevel components. The overall sign quotient merges at most pairs of components. With zero or one extra sign the same argument uses only its loop and reversed-edge cases.

## Clock and arithmetic conclusion

Set \(h=\lfloor L/2\rfloor\). Choose a \(B_h\) family of \(m\) elements, with repetitions allowed in the definition, in a cyclic group of order \(O_k(m^h)\) by the Bose–Chowla construction (for \(h=1\) take distinct elements). A separate constant-size cyclic coordinate, coprime to that order, records each summand as 1 and has modulus \(>L\). One convenient choice uses a field of size a power of 3 and a fixed power of 3 for the summand count, with the Bose–Chowla coordinate of order \(q^h-1\). In the \(h=1\) case the field can be chosen strictly larger than \(m+1\). A relation of norm \(\le L\) must have equal positive and negative counts by the extra coordinate; each side then has at most \(h\) terms and \(B_h\) excludes it by equal padding. CRT makes the two reads a single cyclic clock. Recentring the largest subset fiber by coordinate sign changes preserves this no-short-relation property and yields at least \(2^m/O_k(m^h)\) configurations in the direct layer.

Use the cited mod-\(p^3\) programming and Iwaniec almost-prime step to realize this fixed bank, with total phase error inside the prescribed escape cap. The direct even lift puts the zero fiber below the lower height window. The one-residue-per-layer and complement properties are exactly those of the anchored construction. The physical loop lemma separates the fiber into distinct components; minimizing within each projective component gives strict \(k\)-local minima with the original prescribed escape ratio.

### Physical replay

Check all five-coordinate binary patterns on a four-move segment with equal signed perimeter displacements. The test checks the stronger norm bound before imposing any arithmetic clock.

```javascript
// Physical old-bit trajectories along a double-diagonal square.
// Each of m coordinates is an independent binary lane, but the signed
// displacement at the two perimeter steps must be the SAME.
const lanes=[];
for(let w=0;w<32;w++){
 const [a,b,c,d,e]=Array.from({length:5},(_,i)=>(w>>i)&1);
 if(b-a===d-c)lanes.push([a,b,c,d,e]);
}
let checked=0,tight=0;
function go(i,pa,pb,da,db,net){
 if(i===5){if(net>da+db)throw Error("physical bound");checked++;if(net===da+db)tight++;return;}
 for(const [a,b,c,d,e] of lanes)
   go(i+1,pa+Math.abs(b-a),pb+Math.abs(d-c),da+Math.abs(c-b),db+Math.abs(e-d),net+Math.abs(e-a));
}
go(0,0,0,0,0,0);console.log({lanes:lanes.length,checked,tight});
```
