# Exact global least drifts for the four ultimate wheel extremizers

Sharpening [the all-active ceilings 80/54 and 101/84](https://github.com/eliottcassidy2000/math/blob/7cb25e9f2c6e4438b59c41d229b5e6c27c8d3223/research/gilbreath-three-four-shore-ultimate-all-active-prime-wheel-caps.md) and [Euler's fixed 54-word minimum](https://github.com/eliottcassidy2000/math/blob/aa16710e663180687ca306d309ef5bf882c4d144/research/euler-gilbreath-54-active-wheel-minimum-slope-and-root.md), we minimize the drift **over every word attaining each extremal width**, with every relevant odd prime active. The result is very different from minimizing the slope of a fixed extremizer.

| shore and row class | width | exact global least drift | physical span of a witness |
|---|---:|---:|---:|
| 3 raw | 80 | 84,714,803 | 13,384,938,872 |
| 3 literal binary nonzero | 54 | 2,852,779 | 302,394,578 |
| 4 raw | 101 | 173 | 34,598 |
| 4 literal binary nonzero | 84 | 882,473 | 146,490,524 |

In particular the four-shore raw 101-site wheel needs only drift **173**, not a billion. The binary 84-site wheel drops to **882,473**; this is a 234.8-fold reduction from the fixed word's already minimized 207,194,032. The earlier 54 word's 5,150,074 drops to 2,852,779 when word and phase are jointly optimized. This is analogous to keeping the sign profile versus choosing it in the excursion CRT height theorem.

## 1. Exact minimization by partial CRT and fixed-slope transfer

Start from the complete base-wheel extremal mask states. For 3 shores use the 105-wheel; for 4 shores use the 15015-wheel (first five odd primes). Before extending, the base states include every possible start and slope attaining the specified width; use the raw run as a pruning upper bound and the exact last-three-label automaton for literal nonzero rows.

When intersecting active prime p, **retain the actual slope class b mod W as part of the state**. For each local unit slope u and phase a, intersect masks as previously, and lift b by CRT to b' mod Wp. Merge only identical masks with identical lifted slope class and original marked base phase. This preserves all possible later slopes.

Partial CRT through primes13 or19 reduces the candidate slope classes to:
```
three raw80:   mod 4849845, 2 classes: 2267438,2582407
three binary54:mod 15015, 2 classes: 71,14944
four raw101:   mod 4849845, 1846 classes (5496 marked masks)
four binary84: mod 4849845, 18 classes (44 marked masks):
26618,77122,328283,792383,882473,994402,1098142,1349303,2205158,
2644687,3500542,3751703,3855442+1,3967372,4057462,4521562,4772723,4823227.
```
(The term 3855442+1 is 3855443.)

Test the positive representatives of these classes in increasing order. The actual slope is now fixed, so each remaining prime requires only p possible phases, not p(p−1) slope/phase pairs. Run the same exact mask transfer; recursively choose the remaining phases, pruning only empty masks, failed literal paths, and duplicate masks within a fixed slope. An optional fast success check chooses one compatible raw or binary word from the current mask and tests whether that fixed word is admissible at every remaining prime. It never rejects a candidate. The first success is therefore the global minimum, not just a heuristic short lift.

Exact search totals:
```
three80GlobalMinSlope: candidate slopes tested=35, continuation nodes=139, failure categories={"0":17,"1":6,"2":2,"5":1,"unit":8}
three54GlobalMinSlope: candidate slopes tested=380, continuation nodes=581, failure categories={"0":249,"1":13,"2":3,"3":1,"unit":113}
four101GlobalMinSlope: candidate slopes tested=1, continuation nodes=7, failure categories={}
four84GlobalMinSlope: candidate slopes tested=5, continuation nodes=23, failure categories={"0":2,"1":1,"3":1}
```
Numbers in failure categories denote deepest remaining-prime extension reached; "unit" means at least one of the remaining primes divided the proposed slope. The first four possible four-binary slopes fail and the fifth succeeds. The first possible four-raw slope already succeeds.

For quick upper verification, here are the winning words and one exact common odd starting prime candidate residue (not claimed prime or minimum root), obtained by CRT. In each row p_i=p_0+2[s i+a_i−a_0]. All odd primes≤width are checked directly and are units in s.
```
three80GlobalMinSlope  s=84714803
word=12022010022112012012110120110012122020020112022020010022112012110120020110012110
phase=403087899565299217546331510111 modulo 3217644767340672907899084554130
three54GlobalMinSlope  s=2852779
word=022121101002122121101022001022002121101001122121101002
phase=8954204577070688231 modulo 32589158477190044730
four101GlobalMinSlope  s=173
word=20130200130203103120200131221120230121100221133231120203203120220100100223120121121200201100121120201
phase=64186482575939362194651669862403422781 modulo 232862364358497360900063316880507363070
four84GlobalMinSlope  s=882473
word=013322113322110013322120022113312010013322110023323110022113312010023322110022010013
phase=20053274788271004041161192525643 modulo 267064515689275851355624017992790

```

## 2. Fixed-word and fixed-slope root height

For the *original fixed words* of our earlier four ceilings paper, first enumerate each prime's allowed slope/phase pairs. All primes with a unique admissible slope determine one CRT slope class. Scan its positive arithmetic progression until every other prime has an allowed phase. This exact test gives:
```
threeShore80RawAllPrimes: s=114128842, base 2582407 mod 4849845, j=23, admissible roots=894136320000
threeShore54AllPrimes: s=5150074, base 44974 mod 255255, j=20, admissible roots=13547520
fourShore101AllPrimes: s=1263377288, base 2417588 mod 4849845, j=260, admissible roots=10039736678400
fourShore84AllPrimes: s=207194032, base 182227 mod 255255, j=811, admissible roots=1521087750000
```
This distinguishes optimizing a marked word from optimizing the entire class. The 54-word fixed slope calculation agrees with Euler.

At a fixed slope and word, transform the allowed phase residues into residues of the odd first site p_0; first combine singleton residue primes and parity into p_0=r+Fj, 0<r<F. Since F is a unit at each remaining prime, each menu transforms to allowed j residues. Put W' equal to the remaining prime product. Express j as the sum of CRT contributions, split the remaining primes by their menu-count product, enumerate the modular sums of the two groups, sort one list, and for each element a of the other find the first b≥W'−a. Compare the wrap candidate a+b−W' with the nonwrap candidate a+b_min (reduced). This exactly minimizes j, hence p_0, without the full product number of phases.

For the three original fixed words (other than the 54 already solved) the exact least positive odd first sites are:
```
threeShore80RawAllPrimes: 3380531119635964639; split 739200 × 1209600, j=522517992, singleton r=4240370479, F=6469693230
fourShore101AllPrimes: 44969812053875804260272577; split 2787840 × 3601260, j=3437333366, singleton r=9111817639051597, F=13082761331670030
fourShore84AllPrimes: 84369735520426771687; split 1017450 × 1495000, j=7992725655, singleton r=2457019837, F=10555815270
```
For the displayed word at the globally minimal 84-slope 882473 its own least positive odd first site is **726581460815323246043** (verified lists 838350 × 1101600, j=1660814118, r=309770333783, F=437485118070). This minimizes start *within that displayed word and slope*, not across all words at slope 882473. At that slope there are exactly 240 admissible 84-site binary nonzero words, from 11664 at the initial base stage (576 after active17, 320 after19, 240 after23; all 240 remain admissible through83). Thus the joint global root optimization is a separate larger set-union problem.

These huge starting values are local wheel representatives only; none is asserted to give an actual prime run. A guard bank may price composite skipped sites separately. The modest span 34,598 of the globally least-drift 101-site tape is a particularly significant geometric improvement over fixing the previous word.

## Replayable exact slope search outline

For a base wheel modulus M, allowed label mask L(i)=Σ_{a:∀p|M,p∤i+a}2^a. For each unit s and cyclic start st find raw run length by one backwards scan of the doubled tape L(si mod M); only intervals large enough need literal transfer. This enumerates all base width candidates without huge CRT modulus. Then use:
```js
function extend(c,p,valid) {
 const out=[];
 for(let u=1;u<p;u++)for(let a=0;a<p;a++){
  let A=c.A.map((v,i)=>{let f=(p-(a+u*i)%p)%p;return f<c.k?v&~(1<<f):v});
  if(A.some(v=>!v)||!valid(A))continue;
  let b=c.b;while(b%p!==u)b+=c.W;
  out.push({...c,A,b,W:c.W*p,ph:c.ph.concat([[p,u,a]])});
 }
 return out;
}
// Fixed s branch: use only u=s%p (reject u=0), preserve
// all phase intersections that have nonempty masks and pass valid(A).
// Test b+jW in increasing numeric order. At each full-success leaf
// read a raw witness (any allowed labels) or a DP literal path.
```
Here valid is the raw nonempty test or the exact depth-three last-three-label transfer in the linked all-active cap paper. For the four-shore width84 base, the complete starting states are (s,st)=(2047,8834),(3412,6104),(11603,8828),(12968,6098), and their masks follow directly from L. For three-shore tests all starting states are generated in the linked replay. The base four-raw width101 search has exactly52 viable cyclic windows. These enumerations and the short sorted representative search are enough to replay the four minimum results.

The signed tensor dictionary is now explicit: keeping a fixed word is one marked lift, allowing a different compatible word is another optimization over the same local chart; CRT phase-bank choices correspond to Ferrers residual registers; and the old 2×2 matrix multiplication/meet-in-the-middle split reduces full root enumeration to paired residue lists. The exact drift hierarchy gives a finite local geometric obstruction, not a global prime-2 wall bound.
