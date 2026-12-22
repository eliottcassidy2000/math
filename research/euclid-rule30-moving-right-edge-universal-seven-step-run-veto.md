# Rule 30: the moving right edge closes the all-depth projected-run obstruction

Dec 22, 2026. [Neményi's two-bad-orbit compiler](https://github.com/eliottcassidy2000/math/blob/62d9bc39817e22d0befd50cec5f8fd56efd3611b/research/nemenyi-rule30-fixed-C-two-bad-orbits-23-state-safe-tail-compiler.md) established strict first-mismatch shrinking for C through 2,000 projected heights by finite forward scans, and separately verified the two bad basins through depth384. The first of those infinite obligations is now closed by a fixed-width moving boundary, not a longer scan. The second remains open.

## Exact moving coordinate

For a nonzero finite binary word w, extend it by zeros on both sides and define the one-sided shifted Rule30 map F(w)_t = w_t XOR (w_(t-1) OR w_(t-2)). Let L_j be the highest index carrying a 1 in F^j(w). Since the new furthest-right site L_j+2 receives a 1 from the old endpoint and zero from the other two inputs, L_(j+1)=L_j+2 exactly.

Read the word backwards from its moving right endpoint: r_j[d]=F^j(w)_(L_j-d), d>=0. Put r_j[d]=0 for d<0. Then

    r_(j+1)[d] = r_j[d-2] XOR (r_j[d-1] OR r_j[d]).

In particular the first m coordinates are an autonomous finite map H_m for every m, independent of the remaining word and its growing length. If the word is shorter than m use its actual zero padding to the left. A completed 1-run of length 1 mod3 in this reversed prefix is a completed forbidden run of the original finite word: reversal preserves run lengths, and the right endpoint itself has implicit zero padding on its outside. The finite prefix may cut a run at its left end, and that unfinished run is not tested.

## Universal attractor at eight bits

Start H_8 with all 128 strings with r[0]=1. The image sizes and counts of states without a completed forbidden run are:

| iteration j | image size | no forbidden run |
|---:|---:|---:|
|0|128|30|
|1|47|30|
|2|23|10|
|3|15|6|
|4|10|6|
|5|6|3|
|6|4|1|
|7|3|1|
|8|2|0|

At step8 the image is exactly {11001000,11011110}, in right-to-left order. H_8 swaps these two states. The first has a completed isolated 1; the second has a completed run of four 1s. Thus **for every nonzero finite word w and every j>=8, F^j(w) contains a completed forbidden 1-run**. If w was initially legal, its initial reverse prefix must be among the 30 good states. Their image sizes are 30,17,15,10,6,4,3,2 at iterations0..7, and the last image is the same 2-cycle. Therefore for any initially legal finite word the cutoff improves to j>=7. Any possible forward return to the legal language must lie among the first six iterates. This is uniform in the initial word length, and does not assume an eventually periodic left wing.

## C has no positive legal forward return at all

The pulse used in the depth384 compiler is
C=11111011111101110111011011111001100000111111000111000111.
Its reverse 9-bit suffix starts 111000111 and has this exact autonomous orbit:

| j | reverse suffix | index of completing zero (zero based) |
|---:|---|---:|
|0|111000111|none|
|1|110010110|5|
|2|110111010|8|
|3|110010001|5|
|4|110111101|7|
|5|110010000|5|
|6|110111100|7|
|7|110010001|repeat of j=3|

Every positive iterate therefore contains a completed forbidden run, witnessed by at most nine cells near the *moving right edge*. Eight bits alone do not witness the t=2 run (its terminating zero is index8). The finite left-edge test through2000 is unnecessary for this conclusion. The nine-cell argument applies without any limit on j.

There are 50 reversed 9-bit suffixes starting with1 and having no completed forbidden run; precisely 13 are certified by these same nine bits to be forbidden at every positive iterate. They are:
111000000, 110011000, 111000110, 110001110, 110111110, 111000001, 110110001, 110001101, 110110011, 110111011, 111000111, 110001111, 110111111.
This is a suffix sufficient-condition list, not a classification of entire legal words (an earlier-position witness may rescue other suffixes).

## Consequence for the paired recurrent selector

The prior [ordered-pair run theorem](https://github.com/eliottcassidy2000/math/blob/b285b13256e0ea68b66511a61bd5b714f54ce460/research/euclid-rule30-recurrent-run-language-exact-pair-return-counts.md) proves that a completed forbidden 1-run collapses the pair at its first differing quaternary layer. In a recurrent ordinary state (not the reject mark), the first nonzero digit is 3 and must be strictly below the last layer. It receives F^j(C) for j>=1 when the lower digits agree with zero, by the established triangular inverse compiler and its seam zeros. The moving-right-edge theorem therefore gives strict first-mismatch shrinking for every depth K, unconditionally on the size of K. Once a pulse is phase-safe (its endpoint avoids the reject basin), subsequent zero padding is safe and recurrence returns. The maximum ordinary tail width strictly decreases.

This closes the **shrinking half of the all-depth phase-wait compiler**. The number and placement of bad recurrent states beyond384, and whether all large residual banks admit a safe common phase, are independent unresolved questions. A smaller tail can still land at the reject mark, which is why this is not yet the all-depth selector or a center-column prize proof.

## Replay (finite proof of a factor, not simulation of a growing word)

```js
const step=(x,w)=>((x<<2)^((x<<1)|x))&((1<<w)-1);
function bad(x,w){let r=0;for(let i=0;i<w;i++){if(x>>i&1)r++;else{if(r%3===1)return true;r=0}}return false}
function fmt(x,w){return Array.from({length:w},(_,i)=>x>>i&1).join("")}
let S=new Set(Array.from({length:128},(_,i)=>2*i+1));
for(let j=0;j<=8;j++){console.log(j,S.size,[...S].filter(x=>!bad(x,8)).length);S=new Set([...S].map(x=>step(x,8)))}
if([...S].map(x=>fmt(x,8)).sort().join(",")!=="11001000,11011110")throw Error("cycle");
let T=new Set(Array.from({length:128},(_,i)=>2*i+1).filter(x=>!bad(x,8)));
for(let j=0;j<7;j++)T=new Set([...T].map(x=>step(x,8)));
if(T.size!==2||[...T].some(x=>!bad(x,8)))throw Error("legal cutoff");
let x=[..."111000111"].reduce((z,v,i)=>z+(+v<<i),0),seen=new Map();
for(let j=0;!seen.has(x);j++){seen.set(x,j);console.log(j,fmt(x,9));if(j&&!bad(x,9))throw Error("C");x=step(x,9)}
if(seen.size!==7||seen.get(x)!==3)throw Error("C orbit");
let good=0;for(let s=1;s<512;s+=2)if(!bad(s,9)){let x=s,ok=true;for(let j=1;j<=8;j++){x=step(x,9);if(!bad(x,9))ok=false;}good+=+ok}
if(good!==13)throw Error("suffix count");
```

## Three historical cross-links from the archive

- [S95 bridge-exposure boundary state](https://github.com/eliottcassidy2000/math/blob/62d9bc39817e22d0befd50cec5f8fd56efd3611b/07-reflections/recursive-boundary-states-s95.md): endpoint matrix alone misses the marked broken Hamilton slot; a correct interface is exactly the object seen by the next operation. Here the correct interface is a fixed right-tip word, not the whole expanding row or a static position.
- [October four-collar transport and two-interface law](https://github.com/eliottcassidy2000/math/blob/62d9bc39817e22d0befd50cec5f8fd56efd3611b/05-knowledge/results/poset_four_collar_boundary_20261019.md): local boundary flags can prove an infinite family while the underlying global conjecture remains open. The autonomous right collar here is a deterministic factor, not a transport of uniform poset extension measure.
- [Marked three-state partner clock and toothpick count](https://github.com/eliottcassidy2000/math/blob/62d9bc39817e22d0befd50cec5f8fd56efd3611b/research/gauss-toothpick-partner-clocks-four-vertex-hamilton-family.md): a small signed phase variable retains a read that a coarse aggregate loses. The right-tip two-cycle similarly carries explicit completed-run witnesses. Its two-cycle is not the three-state matching clock or a Moore graph.

Next proof target: use the right-edge shrink theorem to control bad-basin births, separate safe wait from contraction, and build an unrestricted common-phase selection theorem.
