# 205 — Exact noisy-target budget for projective evaluation and ternary plane census

2026-12-23. Independent mathematical extension of [three-query LCC note](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000205-three-query-lcc-bound). This session read intro.tex, sums.tex and examples.tex in full; the broad proof sections are still queued. The examples reconstruct a quadratic by three other points on a projective line. The entropy argument uses stationary trades of paired summands and quotient blur; it concerns randomized local correction, not our deterministic target-only budget. No Lean run or general LCC theorem verification claimed.

Concurrent credit: U0CR4NGT013 derived exact minimum recovery geometry and line blocking; U0CR68U5YP4 independently derived the at-most-2d short-recovery lemma and the conic threshold. The former subsequently classified genuine 5-point quadratic banks in all projective dimensions (36 at q=3, 9600 at q=5). Our extension uses their short-recovery lemma to price adversarial corruptions, and independently enumerates the complete ternary noisy-target spectrum.

## Theorem (all q, 1 <= d < q)
Let T be a marked point in PG(r-1,q), r>=3, and B a subset of distinct other sites. Read evaluations of all homogeneous degree-d forms at fixed normalized representatives. A bank has target distance
  delta(B)=min_{f(T)=1} |{P in B:f(P) != 0}|.
The target is recoverable with e arbitrary erroneous answers and s known erasures iff delta(B)>=2e+s+1. Necessity: after s erasures, two codewords differing at T and at <=2e surviving sites can give the same received word by splitting those sites. Sufficiency: no two distinct target values compatible with the received word can differ at <=2e+s sites. This is a deterministic fixed bank, not an adaptive query claim.

Write n_L for the number of bank sites on each line L through T (at most q). Set C(B)=sum_L max(0,n_L-d). Always delta(B)>=C(B), since a nonzero binary degree-d form with f(T)=1 has at most d projective roots, and the punctured target lines partition the bank.

If m=|B| and 1<=D<=m with m-D+1<=2d, then exactly:

    delta(B)>=D iff C(B)>=D.                                    (1)

Proof of the short-recovery ingredient: at most 2d distinct sites S, with no d+1 on any target line, can be partitioned into <=d groups of size 1 or 2, every pair from distinct target lines. Indeed if |S|>d, choose |S|-d disjoint cross-class pairs in the complete multipartite graph; its maximum matching size is min(floor(|S|/2), |S|-max class size), both at least |S|-d. The matching formula follows by greedily taking the two largest classes (or by Hall). A pair spans a projective line not containing T, and a singleton is not T; choose a homogeneous linear form vanishing on each group but nonzero at T. Multiply the forms, pad to degree d by a form nonzero at T if needed, and scale to f(T)=1. Thus S cannot determine T. If at least d+1 sites are on a line through T, interpolation determines T. This proves the ingredient.

If C(B)<D, delete C(B) sites to leave at most d per line, and retain exactly m-D+1 sites among the survivors. This set is <=2d, so the separating form just constructed vanishes there. Thus delta(B)<=D-1. The reverse direction was the general lower bound. This proves (1).

## Exact first two noise bands

With D=2e+s+1, assuming r>=3, the exact smallest fixed bank is

    D+d,                  1<=D<=q-d;
    D+2d,                 q-d<D<=2(q-d).                        (2)

For the first band a single line with D+d sites attains; fewer sites cannot leave d+1 after D-1 deletions. In the second band, two target lines each with at most q sites split D into two positive charges <=q-d, attaining D+2d. Any smaller bank has m-D+1<=2d, hence requires C(B)>=D by (1). One active line cannot provide D; at least two active lines are necessary and each costs d additional sites, giving m>=D+2d, contradiction.

In particular for quadratics:
- q=5: target distances 1,2,3,4,5,6 need exactly 3,4,5,8,9,10 reads.
- q=3: distances 1,2 need 3,6. Beyond that the theorem does not decide; indirect conic recoveries can survive even after direct line certificates vanish.

At D=q-d+1 there is a genuine d+1 jump in optimum, not an extrapolation of a smooth linear rate. This is a precise first 3-to-5 finite-field change: with one wrong answer, F5 needs five reads, whereas F3 in PG(2,3) needs nine.

## Complete PG(2,3) quadratic fixed-bank census

Normalize T=[1,0,0]. The 12 other projective sites are normalized by first nonzero coordinate being 1. All 243 normalized target-distinguishing quadratics are
  x^2+a xy+b xz+c y^2+d yz+e z^2  (a,b,c,d,e in F3).
For each of 4096 possible banks compute delta(B) by intersecting their supports. The exact counts by size and distance (columns 0 through 5) are:

    0:  1,0,0,0,0,0
    1:  12,0,0,0,0,0
    2:  66,0,0,0,0,0
    3:  216,4,0,0,0,0
    4:  459,36,0,0,0,0
    5:  612,180,0,0,0,0
    6:  252,666,6,0,0,0
    7:  36,612,144,0,0,0
    8:  0,180,315,0,0,0
    9:  0,0,216,4,0,0
   10:  0,0,0,66,0,0
   11:  0,0,0,0,12,0
   12:  0,0,0,0,0,1

Distances 1..5 require exactly 3,6,9,11,12 reads. At D=3, the four optimum banks coincide with unions of any three of four punctured target lines. At D=4, 11 reads beat the line-only formula 12: a bank with one missing point has three complete lines but distance four. At D=5 the full plane has line charge four but target distance five. This is the quantitative gain from the coupled, nonlocal five-point recoveries, not just additional disjoint triples.

Exact replay in JS (no external dependencies):

```js
let pts=[];
for(let x=0;x<3;x++)for(let y=0;y<3;y++)for(let z=0;z<3;z++)
 if([x,y,z].find(i=>i)===1&&!(x===1&&y===0&&z===0))pts.push([x,y,z]);
let masks=[];
for(let a=0;a<243;a++){
 let t=a,c=[];
 for(let i=0;i<5;i++){c.push(t%3);t=Math.floor(t/3)}
 let m=0;
 for(let i=0;i<12;i++){
  let [x,y,z]=pts[i];
  if((x*x+c[0]*x*y+c[1]*x*z+c[2]*y*y+c[3]*y*z+c[4]*z*z)%3)m|=1<<i;
 }
 masks.push(m);
}
function pop(x){let k=0;while(x){x&=x-1;k++}return k}
let by=Array.from({length:13},()=>Array(6).fill(0));
for(let B=0;B<4096;B++){
 let delta=Math.min(...masks.map(m=>pop(m&B)));by[pop(B)][delta]++;
}
console.log(by);
```

This is 995,328 exact support comparisons, not a randomized sample.

## Archive bridges and proof boundaries
- [October Pythagorean conic graph](https://github.com/eliottcassidy2000/math/blob/60a8c0fb4442bec0c048aa7cdc0eb58416b4a177/05-knowledge/results/pythagorean_form_conic_graphs_rp_margin_20261018.md): the same projective conic over the smallest fields that produces Petersen graph geometry provides indirect recovery, but we need marked evaluation values, not merely the graph.
- [November conic square hides the arrow](https://github.com/eliottcassidy2000/math/blob/60a8c0fb4442bec0c048aa7cdc0eb58416b4a177/05-knowledge/results/chanpak_moonshine_prime_blocks_20261118/CONIC_SIGN_LOSS_AND_TARGET_LIFT.md): the signed lift is essential to recover directed arcs; our target certificate likewise keeps actual evaluation representatives. The unmarked projective graph alone is not the code.
- [Fermat cubic norm-pencil erasure spectrum](https://github.com/eliottcassidy2000/math/blob/60a8c0fb4442bec0c048aa7cdc0eb58416b4a177/05-knowledge/results/fermat_binary_norm_pencil_elliptic_erasure_spectrum_20261211.md): their marked target can survive rank loss; here target decoding differs from retaining direct line certificates once m-D+1>2d. Their character-sum spectrum is a different observation model.
- [Ternary Collatz erasure clocks](https://github.com/eliottcassidy2000/math/blob/60a8c0fb4442bec0c048aa7cdc0eb58416b4a177/05-knowledge/results/chan_pak_collatz_ternary_erasure_clocks_20261210.md): the exact target may survive loss of an initial register, but neither finite clock mechanism proves integer Collatz descent.

The next problem is whether there is a similarly explicit third-band formula; the ternary plane census shows why simply buying independent lines ceases to be optimal. For an actual tournament- or prime-derived tape the evaluation model must first be proved; none of the claims here establishes Chan–Pak, Gilbreath, or a general LCC lower bound.
