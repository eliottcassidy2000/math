# Complete actual-contact histogram on saturated nine-cube boards

A saturated nine-cube board has 40 centers. Its **actual** number c of distance-one contacts can be any of 0, 2, or 4 through 20, and cannot be 1 or 3. Thus its actual isolated-center counts are **40, 36, and every even count from 32 down to 0**. This is a different statistic from the at-least-mark frontier: one may designate fewer marks than actually available.

The result extends the [exchange barrier and one-contact veto](https://github.com/eliottcassidy2000/math/blob/62fe28e98361233897c67d8194e916537bd45073/research/split-witt-nine-cube-flat-frontier-exchange-barrier.md), [Euler’s minimum-trade compatibility](https://github.com/eliottcassidy2000/absolute-shtuka/blob/93c3829d290a82ab93f980ba493ca9f330f2a59d/sources/split-witt-nine-cube-eight-minimum-trades-gluing.md), and [Hadamard’s exhaustive fixed 72-word support](https://github.com/eliottcassidy2000/abstract-structures/blob/d300cf8ca812a0a8ef6eb8aecfcc378d9a804b93/abstract-concepts/witt-nine-cube-minimum-trade-support-exhaustion.md). Those fix an all-marked parent or a local menu; the new census permits every other word and every pair of parity shores.

## Global reduction and data

Puncture one coordinate of either shore: its same-parity distance-four constraint gives a length-eight distance-three code, so it has at most 20 words. A saturated board therefore has 20 on each shore. Use the classical [Östergård–Baicheva–Kolev classification](https://users.aalto.fi/~pat/72.html) and [three length-nine size-20 distance-four representatives](https://users.aalto.fi/~pat/opt/20_4.txt). The first two representatives are entirely even; call them A and B. The third has both parities: for example its 0 is even and 436 is odd. A cube isometry globally preserves or swaps parity, so the third type does not occur as a shore. This census relies on that published completeness result, not on a fresh reclassification of distance-four codes.

Fix one even shore of type i. Let W_i be the indicator of its set of odd distance-one neighbors. Two even centers cannot share a neighbor, so there are exactly 180 such odd words. For an opposite shore T, c=sum_{x in T} W_i(x). No other cross constraint is needed: distances between shores are odd, and contact edges already form a matching.

For each source type j, exhaust all 9! coordinate permutations modulo even translations, then run every odd translate of each resulting orbit representative. The translation canonicalizer minimizes over anchors of minimal within-code distance-four degree, a nonempty invariant set. This suffices because translating a code and its anchor by the same amount leaves the centered code unchanged. Conversely equal centered codes differ only by a translation. Only 22,680 classes survive for each source. Each has trivial translation stabilizer, so there are 22,680·256=5,806,080 distinct opposite shores of each type. The same total holds for even shores of each type. Consequently the full number of labelled saturated boards is **134,842,259,865,600**, all counted once by their named even/odd shores.

## Conditional histogram

Rows are for a fixed even shore of the indicated type i, with all odd shores of type j. Entries correspond to c=0,1,…,20.

```
AA 1 0 2 0 14 0 236 816 5155 18464 85954 273520 649159 1104176 1337688 1160144 736964 323920 95608 13040 1219
AB 0 0 0 0 4 32 268 920 3132 17688 74660 263384 659068 1125760 1353628 1162008 717836 314440 96916 14968 1368
BA 0 0 0 0 4 32 268 920 3132 17688 74660 263384 659068 1125760 1353628 1162008 717836 314440 96916 14968 1368
BB 0 0 18 0 8 128 528 272 2372 17616 79890 258552 654015 1159192 1351340 1124968 710594 322392 102296 18704 3195
```

In particular all-isolated boards occur only in A/A; every fixed even A has one such opposite. Two contacts occur only within the same type, in two opposites for a fixed A and eighteen for a fixed B. Four-contact boards occur in all pair-type cells. The absence of three contacts is global, not a statement about the minimum-trade support.

## Independent moment cross-check

For a uniform odd shift the mean contact count is exactly 180·20/256=225/16 in every pair-type cell; shifts alone erase this distinction. Let D_j(r) be the number of ordered pairs of distinct words in source type j at distance r, and Q_i(r) the corresponding number in the odd neighbor set of the even shore. Under uniform coordinate permutations and odd shifts, a named ordered pair of distance r is uniform among the 256 binomial(9,r) ordered odd pairs at that distance. Hence the second factorial moment is the sum of D_j(r)Q_i(r)/[256 binomial(9,r)] over r. For r=4,6,8 respectively, D_A=(264,96,20), D_B=(272,88,20), Q_A=(15816,10720,1076), Q_B=(15968,10520,1028). This predicts **188137/1008, 188071/1008, 1493/8** for AA, AB/BA, and BB, agreeing with direct histogram summation. Thus the second factorial moment sees the pairing even though the mean sees none; the full support proves the two missing counts.

## Archive transfers

- [Prime-ending circulation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md) keeps named charges before summing a closed wheel. Here the exact first-moment conservation is a translate average, not independence or a model for real primes.
- The [fixed-short ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) distinguishes an envelope from actually occupied counts. In this setting the relevant polynomial is the whole contact histogram and the 1/3 holes are invisible from the optimal mark frontier.
- The [radial band filter](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/radial-band-filter/README.md) groups by distance before comparing local data. Here separating pair-distance bands yields the exact second-moment formula, while the first moment is universal. A labelled tournament can store selected XOR directions in its arc coordinates; permutation/translation quotienting here is only for the cube, not an unlabelled tournament invariant.

## Executable census

```js
const raw=[[0,63,85,90,99,142,147,184,201,228,263,281,298,365,368,417,438,450,476,507],[0,63,75,86,101,120,142,147,169,221,226,263,281,298,332,371,404,449,474,495]];
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const weights=Array.from({length:512},(_,x)=>pop(x));
const odd=weights.map((v,x)=>v%2?x:-1).filter(x=>x>=0);
const candidates=raw.map((B)=>{const sig=B.map(x=>B.filter(y=>weights[x^y]===4).length);
 return B.map((x,j)=>sig[j]===Math.min(...sig)?x:-1).filter(x=>x>=0);
});
const W=raw.map(A=>weights.map((v,x)=>+A.some(y=>weights[x^y]===1)));
let hist=raw.map(()=>raw.map(()=>Array(21).fill(0))),seen=raw.map(()=>new Set());
const word=Array.from({length:512},(_,x)=>String.fromCharCode(x+40));
let perm=[],pMap=new Int16Array(512);
function visit(mask){
 if(mask===511){
  pMap[0]=0;
  for(let x=1;x<512;x++){const q=x&-x;pMap[x]=pMap[x^q]|(1<<perm[31-Math.clz32(q)]);}
  for(let j=0;j<2;j++){
   const P=raw[j].map(x=>pMap[x]);let best=null,R;
   for(const x of candidates[j]){
    const t=pMap[x],S=P.map(y=>y^t).sort((a,b)=>a-b);
    const key=S.map(x=>word[x]).join('');
    if(best===null||key<best){best=key;R=S;}
   }
   if(seen[j].has(best))continue;
   seen[j].add(best);
   for(let i=0;i<2;i++){const F=W[i],H=hist[i][j];
    for(const u of odd){
     let v=0;for(let k=0;k<R.length;k++)v+=F[u^R[k]];
     
     H[v]++;
    }
   }
  }
  return;
 }
 for(let j=0;j<9;j++)if(!(mask>>j&1)){perm.push(j);visit(mask|1<<j);perm.pop();}
}
visit(0);

const want=[[[1,0,2,0,14,0,236,816,5155,18464,85954,273520,649159,1104176,1337688,1160144,736964,323920,95608,13040,1219],[0,0,0,0,4,32,268,920,3132,17688,74660,263384,659068,1125760,1353628,1162008,717836,314440,96916,14968,1368]],[[0,0,0,0,4,32,268,920,3132,17688,74660,263384,659068,1125760,1353628,1162008,717836,314440,96916,14968,1368],[0,0,18,0,8,128,528,272,2372,17616,79890,258552,654015,1159192,1351340,1124968,710594,322392,102296,18704,3195]]];
if(seen.some(a=>a.size!==22680)||JSON.stringify(hist)!==JSON.stringify(want))throw Error('census');
for(const B of raw)if(B.some(x=>x!==0&&B.every(y=>B.includes(y^x))))throw Error('translation stabilizer');
console.log({orbitClasses:seen.map(a=>a.size),hist});
```

This is finite geometric comparison, not arithmetic descent or an absolute-shtuka proof.
