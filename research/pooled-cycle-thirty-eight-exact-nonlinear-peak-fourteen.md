# Fourteen is the exact peak of a ten-read 38-cycle

**Exact without a carrier restriction.** On the 38-cycle with one wrong report, the least possible maximum support of a ten-read fixed pooled bank is **14**. There is a bank with all ten supports of size 14, of total incidence **140**. This is an exact peak result, not a claim that 140 minimizes total incidence. Within **any affine translate of a linear distance-three code**, the exact minima are total **148** and peak **16**, attained simultaneously. Thus the nonlinear bank genuinely improves on every translated linear distance-three carrier of that width, not merely the standard shortened Hamming coordinates.

The [nine-cut obstruction at length 38](https://github.com/eliottcassidy2000/math/blob/431c09b52e6a8ce36b3a73d9a23fe2b9a7e87551/research/pooled-cycle-nine-cut-interval-and-thirty-eight-gap.md) fixes the earlier read budget. The [standard-shortening calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/eb72975c9a5c4e4ec36420a34e6eb304eee72aeb/concepts/cut-codes/c38-ten-cut-shortened-hamming-exact-load.md) gave total 150 and peak 16 for one choice of ten parity columns. Here the signature family has 38 binary words of length ten, distance at least three, and XOR zero; the actual cut appears by prefix integration of each signature coordinate.

## Why peak twelve is impossible

Each column count is even, so peak below 14 would give total incidence at most 120. The number of weight-three words is at most 15, since their triples cannot reuse any of the 45 coordinate pairs.

* If the zero word appears, there are no words of weight one or two. The total is at least \(4\cdot37-15=133\).
* If a word of weight one appears, it is unique. The weight-two and weight-three supports avoid its coordinate. Weight-two supports are disjoint, so there are at most four, and weight-three supports on the other nine points number at most twelve. Counting each remaining word at weight at least four gives \(4\cdot38-3-2\cdot4-12=129\).
* If neither appears, let \(a\) count the weight-two words and \(b\) the triples. Then \(a\le5\) and \(3b\le45-a\), since no triple contains one of the disjoint weight-two pairs and no two triples use the same pair. Hence \(2a+b\le23\), so the total is at least \(4\cdot38-23=129\).

The total is even for a closed bank, giving a universal floor of 130, which suffices for the peak bound.

## A nonlinear balanced bank

The following 38 words are an explicit certificate at peak 14. They were found by taking the fifth representative in the [Östergård–Baicheva–Kolev length-ten catalogue](https://users.aalto.fi/~pat/opt/72.txt), translating by 203, and minimizing weight at cardinality 38 and XOR zero before checking the column caps. No completeness assertion about the external data is used for this upper bound. The replay below verifies the words directly.

    204 210 225 244 173 162 184 104 102 115
    0 7 25 30 43 392 387 404 330 321 368 269 274 292
    650 641 676 585 578 596 524 531 560 960 774 792 789 801

All ten columns are distinct and nonzero, each with 14 ones. Thus the peak drops by six from the forced support 20 on the neighboring optimal nine-read 39- and 40-cycles, while retaining a full physical pooled cut bank.

## All affine-linear carriers have total at least 148

A linear code of length ten and distance at least three that contains at least 38 words must have dimension six: size at least 64 by linearity, and size at most \(\lfloor 1024/11\rfloor<128\) by the sphere bound. Its four-row parity-check matrix has ten distinct nonzero columns. In \(\mathbf F_2^4\), look instead at the **five omitted points**.

If these have rank three, they are the complement of a pair in the seven nonzero points of a plane, so all such choices are equivalent. In rank four their sole linear dependence has support size 3, 4, or 5, and that size determines the equivalence class by normalizing a basis. Thus all carriers, even after arbitrary translations, reduce to four choices of deleted columns and sixteen syndromes each. Summing the **38 lightest words**, without needing the XOR test, gives the respective lower bounds **150, 148, 149, 148** over the cosets of the four types. So total is at least 148 for a closed affine-linear packet. This already excludes peak 14; no parity optimization on every coset is needed for that lower bound.

For equality, delete columns \(1,2,3,4,8\) and use syndrome 4. The replay supplies 38 words of XOR zero whose sorted loads are six 14s and four 16s. They attain both carrier minima.

Three archive transfers: the [mixed Schur packets](https://github.com/eliottcassidy2000/math/blob/3289ce7fb9158a13a46e339f68ee5732fe0362c2/research/mixed_cube_root_schur_packets_and_gcd511_sharp_20261214.md) separate closure of the full packet from the choice of individual representatives; [Moore walk-Gram compression](https://github.com/eliottcassidy2000/math/blob/3289ce7fb9158a13a46e339f68ee5732fe0362c2/research/moore57-support90-walk-grams-exact-28-index.md) leaves a specific named residual rather than an unmarked rank; and the [nonlinear Selfridge readout](https://github.com/eliottcassidy2000/math/blob/3289ce7fb9158a13a46e339f68ee5732fe0362c2/research/rule90-selfridge-nonlinear-readout-size-degree.md) distinguishes a linear-carrier lower bound from a bound across all observers. Here the distinction changes the sharp peak.

## Self-contained replay

The following verifies both witnesses and the 64 lightweight affine carrier comparisons.

```js

const nlin=[204,210,225,244,173,162,184,104,102,115,0,7,25,30,43,392,387,404,330,321,368,269,274,292,650,641,676,585,578,596,524,531,560,960,774,792,789,801], lin=[7,28,42,49,78,85,99,120,136,147,165,193,218,236,267,272,294,322,345,372,388,425,434,480,525,534,544,580,617,626,642,665,692,720,769,794,812,840];
const pc=n=>{let r=0;for(;n;n&=n-1)r++;return r;},sy=(w,L)=>L.reduce((s,a,i)=>w>>i&1?s^a:s,0);
function check(C){
 const S=Array.from({length:10},(_,j)=>C.map(x=>x>>j&1).join(""));
 if(C.length!==38||C.reduce((x,y)=>x^y,0)||new Set(C).size!==38||
 C.some((x,i)=>C.slice(i+1).some(y=>pc(x^y)<3))||
 new Set(S).size!==10||S.some(s=>!s.includes("1")))throw Error("bad bank");
 return S.map(s=>s.split("1").length-1).sort((a,b)=>a-b);
}
if(check(nlin).join()!==Array(10).fill(14).join())throw Error("nonlinear loads");
const rep=[[1,2,3,4,5],[1,2,3,4,8],[1,2,4,7,8],[1,2,4,8,15]];
const cols=D=>Array.from({length:15},(_,i)=>i+1).filter(a=>!D.includes(a));
if(lin.some(w=>sy(w,cols(rep[1]))!==4)||check(lin).join()!==[14,14,14,14,14,14,16,16,16,16].join())throw Error("linear loads");
const lows=rep.map(D=>{
 const L=cols(D),G=Array.from({length:16},()=>[]);
 for(let x=0;x<1024;x++)G[sy(x,L)].push(pc(x));
 return Math.min(...G.map(C=>C.sort((a,b)=>a-b).slice(0,38).reduce((x,y)=>x+y,0)));
});
if(lows.join()!=="150,148,149,148")throw Error("carrier floor");

```
