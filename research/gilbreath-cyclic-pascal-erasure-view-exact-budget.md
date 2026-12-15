# Exact fault-tolerant view budgets for a cyclic trailing Pascal window

The [four-clock prime certificate](https://github.com/eliottcassidy2000/math/blob/7b91db1d873c19e6c5bbdbe8ad2d8fda3ddb64ff/research/gilbreath-four-clock-two-trailing-blocks-exact-certificate.md) uses two views to remove a two-degree trailing ambiguity. The [Pascal-selector reduction](https://github.com/eliottcassidy2000/math/blob/921e074993d7806e27ef64d5d336aabd8eb06001/research/gilbreath-pascal-two-views-strip-all-ragged-defects.md) treats arbitrary placements of a consecutive trailing degree interval and uses coordinate selectors with no lost reports. Here we price **distinct projective linear views** and erased certificates exactly, for short complements. This is a selector theorem; specific physical prime banks must still check anchored rank of the chosen views.

Let L be the low-digit radix (a power of the coefficient characteristic for the Lucas application). The forbidden degrees occupy a cyclic interval of m=L−C residue positions, with 1≤C≤L/2. We want at least t distinct surviving directions for every placement before erasing up to t−1 reports. A nonzero linear read on the L low positions is expressed, via the invertible Pascal change of basis, by its coefficients on the L local Newton digits. Modulo scalar these are projective directions over F_q. A view kills the entire trailing ambiguity precisely when its nonzero Newton coefficient support lies in the allowed cyclic C-window. Indeed for each forbidden basis element its low coefficient must vanish; its high-address Newton factor is not the zero function. This is a guarantee about a whole trailing-coordinate space, not about cancellation on a particular unknown vector.

## The exact tariff

For each shortest window length j≤C, define
```
a_1=1,    a_j=(q−1)q^(j−2) for j≥2,
d_j=C−j+1,    B_j=Σ_(i≤j) a_i d_i,    B_0=0.
```
If t>B_C=(q^C−1)/(q−1), the requirement is impossible. Otherwise let j be the least index with B_j≥t. The minimum number of distinct views is exactly
```
L Σ_(i<j) a_i + ceil( L(t−B_(j−1))/d_j ).
```
For example on the original binary radix-four bank with m=2, one, two, or three witnesses per placement cost **2, 4, or 8** distinct views. On radix eight with C=3 the progression for t=1 through 7 is **3, 6, 8, 12, 16, 24, 32**. The last five entries require some genuinely mixed views once all eight coordinate selectors have been used.

## Why the formula is exact

A helpful support with at least two sites has a unique shortest cyclic interval: the omitted gap is longer than half the cycle because j≤C≤L/2. For a fixed starting position and span j, normalize the first coefficient to 1, require the last coefficient to be nonzero, and choose the interior coefficients arbitrarily. This gives a_j distinct views at every start. A singleton has one view at its start. A span-j view serves exactly d_j successive window starts.

Summing incidence over all L windows, any feasible bank has total service at least Lt. Sorting all possible views by service count, filling the shorter spans first maximizes total service at every budget. This yields the displayed lower bound. It also yields B_C, or equivalently count all projective directions on one C-window.

For the upper bound, include every shorter span. At span j, each fixed coefficient pattern gives an orbit of L translations. Include as many whole such orbits as the remaining budget permits. If k<L translations remain in a partial orbit, choose the cyclic mechanical word with start indicators
```
floor((s+1)k/L) − floor(sk/L).
```
Every cyclic interval of d_j starts contains at least floor(k d_j/L) chosen translations, by telescoping. Exactly that interval of starts serves each allowed window. Whole orbits contribute d_j uniformly and shorter spans contribute B_(j−1) uniformly. The ceiling in the formula therefore gives at least t witnesses at **each** window, and all directions in the construction are distinct.

This interval restriction is different from the [universal projective-flat erasure problem](https://github.com/eliottcassidy2000/math/blob/5fb7806d6c27fd6a2e042706cb1c4030732df948/research/gilbreath-projective-view-robust-erasure-exact-flat-budgets.md), where the hidden kernel is arbitrary. The [marked dyadic two-depth geometry](https://github.com/eliottcassidy2000/math/blob/2d768e09c0829b304884bace4ea7179e0e9abf6e/research/gilbreath-one-two-depth-exact-all-noise-tradeoff.md) similarly separates a cyclic address constraint from an unrestricted linear-query bound. This proof neither assumes that every mixed selector has yet been certified on primes nor bounds integer wall heights.

## Replay

The construction check covers 30,870 budgets; the brute force enumerates all subsets of the labeled span views for four small banks.
```js
function plan(L,C,q,t){
 const layers=Array.from({length:C},(_,i)=>i?(q-1)*q**(i-1):1);
 let cost=0,prior=0;for(let i=0;i<C;i++){const a=layers[i],d=C-i,v=a*d;if(t<=prior+v){const k=Math.ceil(L*(t-prior)/d),whole=Math.floor(k/L),part=k%L;
 const mins=Array.from({length:L},(_,x)=>prior+whole*d+Math.floor((x+d)*part/L)-Math.floor(x*part/L));
 if(Math.min(...mins)<t||k>a*L)throw [L,C,q,t,i];return cost+k;}prior+=v;cost+=a*L;}return Infinity;
}
function brute(L,C,q){
 const masks=[];for(let len=1;len<=C;len++)for(let j=0;j<L;j++){let mask=0;for(let x=0;x<=C-len;x++) mask|=1<<((j+L-x)%L);for(let a=0;a<(len===1?1:(q-1)*q**(len-2));a++)masks.push(mask);}
 const tmax=(q**C-1)/(q-1),best=Array(tmax+1).fill(Infinity);
 for(let subset=0;subset<2**masks.length;subset++){const m=Array(L).fill(0);let k=0;for(let i=0;i<masks.length;i++)if(subset>>i&1){k++;for(let s=0;s<L;s++)m[s]+=(masks[i]>>s)&1;}const t=Math.min(...m);for(let i=0;i<=t;i++)best[i]=Math.min(best[i],k);}
 for(let t=1;t<=tmax;t++)if(best[t]!==plan(L,C,q,t))throw [L,C,q,t,best[t]];
 return [L,C,q,best];
}
let checked=0;
for(const q of [2,3,5])for(let L=2;L<=16;L++)
 for(let C=1;C<=Math.min(6,L>>1);C++)
  for(let t=1;t<=(q**C-1)/(q-1);t++){plan(L,C,q,t);checked++;}
if(checked!==30870)throw Error(checked);
for(const z of [[4,2,2],[5,2,2],[6,2,2],[4,2,3]])console.log(brute(...z));
```
