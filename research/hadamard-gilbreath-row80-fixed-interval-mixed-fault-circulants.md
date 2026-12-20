# Row 80: sharp fixed interval banks with erasures and silent errors

[Lagrange](https://github.com/eliottcassidy2000/math/blob/d531031195f588a3f07bff1e4754681a70cec6a0/research/lagrange-gilbreath-row80-sharp-fourteen-interval-bits.md) and [Shannon](https://github.com/eliottcassidy2000/math/blob/3a0074b5208ef106277df3ff91ca1dc3de946cb6/research/shannon-gilbreath-wheel47-row80-sharp-fourteen-interval-bits.md) give the sharp fault-free 14 interval budget for certifying the actual row 80 from the first 262,144 half-gaps and the linked wheel through 47. With a fixed bank of distinct intervals, put h=2t+e+1 for t silent errors and e announced erasures. For every 2<=h<=23, the exact optimum is **12h**. In particular one erasure needs 24 intervals (the raw-only fixed bank needs 50), one silent error needs 36, and one of each needs 48. No exact gap values, endpoint, or additional prime tests are used. We make no sharp claim for h>=24.

## Lower bound: 24 disjoint cut supports

The following 24 allowed bad tapes each edit one local group only. Their **displacement supports on prefix-cut positions** are pairwise disjoint. For a fixed bank to separate the reference from a particular witness with t errors and e erasures, their words of true answers must differ at at least h coordinates. Otherwise erase up to e differences and split the remaining at most 2t between the two sides, creating a common received word. A queried interval can distinguish the reference from at most two witnesses, since each of its endpoints lies in at most one displacement support. Thus at least 24h/2=12h intervals are necessary even if every response is the full integer sum.

## Upper bound: a connected circulant retaining both signs

Keep a 24-cut cover, recorded below with signs 1=positive and 2=negative. Each entry's displacement, in units of two half-gap counts, belongs to {0,+1} or {0,−1} with the prescribed sign for **every** compatible tape. Each bad tape changes at least one of these marks (18 relevant excursion groups, 6,698 local choices, of which 4,147 are bad). Therefore its residues on the 24 marks are nonconstant modulo 3: a constant must be zero, since both signs occur. Checking an interval sum mod 3 matches the reference precisely when its endpoint displacements agree.

Arrange the marks in a cyclic order indexed 0 to 23. Connect offsets ±1,...,±floor(h/2); if h is odd also connect antipodes (offset 12). This has 12h edges, each a distinct named interval. Every nontrivial cut uses at least h edges. Here is a direct argument for this circulant: choose the smallest nonempty side A of any minimum cut, with |A|<=12. Distinct translates of A cannot intersect: their union would be proper, and submodularity of the cut function would force the intersection to attain the same minimum, contradicting smallest size. So A is a coset of a subgroup. Each vertex in A has the same positive exterior degree k (positive because the graph is connected), and h-k<=|A|-1. Its cut has |A|k >= |A|-1+k >= h edges. A singleton attains h. A nonconstant residue coloring thus has at least h mismatching intervals, by taking a single color class. Accept exactly when the unerased replies disagree with their reference residues at most t times.

## Replay

Use the complete admitted excursion compiler in the [higher-order note](https://github.com/eliottcassidy2000/math/blob/8894203d7b67ef97c74e0b7241e99ce5c4c77160/research/hadamard-gilbreath-wheel47-higher-order-obstruction-lifetimes.md), not just the maximal support list. In each group that has any coalescence later than 80, save all its records as `[group,records.map(([v,c])=>[v,c,v.map(i=>delta[i]/2)])]`, where delta[i] is the raw signed half-gap edit (the source calls this array d). Call that list G. The following replay independently verifies the cut support witnesses and the mark ledger, then compiles the bank. If p includes the prime 2 as p[0], the expected bit at [a,b) compares the observed residue to (p[b+1]-p[a+1])/2 modulo 3.

```js
const V=[[31554,2],[99445,2],[100985,2],[104065,1],[104073,2],[104077,1],[126171,1],[141332,2],[149679,2],[149687,1],[152548,2],[157674,1],[161438,2],[161445,1],[163628,1],[189715,2],[202317,2],[224659,2],[225278,1],[225963,2],[235563,1],[235564,2],[235590,2],[256419,2]];
const W=[[751,[31553,31554],97,[-1,1]],[2423,[99444,99445],88,[-1,1]],[2456,[100984,100985],90,[-1,1]],[2532,[104064,104065],110,[1,-1]],[2532,[104072,104073],96,[-1,1]],[2532,[104076,104077],86,[1,-1]],[3079,[126170,126171],83,[1,-1]],[3449,[141331,141332],94,[-1,1]],[3667,[149678,149679],97,[-1,1]],[3667,[149686,149687],108,[1,-1]],[3740,[152541,152542,152547,152548],88,[-1,1,-1,1]],[3868,[157673,157674],97,[1,-1]],[3972,[161437,161438],88,[-1,1]],[3972,[161444,161445],84,[1,-1]],[4029,[163627,163628,163635,163636],81,[1,-1,-1,1]],[4652,[189714,189715],92,[-1,1]],[4946,[202316,202317],104,[-1,1]],[5491,[224658,224659],128,[-1,1]],[5502,[225277,225278],85,[1,-1]],[5516,[225962,225963,225966,225967,225969,225970,225973,225974],81,[-1,1,-1,1,1,-1,-1,1]],[5732,[235563,235564],96,[-1,1]],[5732,[235562,235563,235567,235568],85,[1,-1,-1,1]],[5732,[235589,235590],84,[-1,1]],[6239,[256418,256419],90,[-1,1]]];
function shift(v,s,c){return v.reduce((a,q,i)=>a+(q<c?s[i]:0),0);}
const H=new Map(G), used=new Set();
for(const [g,v,d,s] of W){
 if(!H.get(g).some(([u,b,a])=>b===d&&d>80&&String(u)===String(v)&&String(a)===String(s)))throw Error('witness');
 for(let c=v[0]+1;c<=v.at(-1);c++)if(shift(v,s,c)){
   if(used.has(c))throw Error('witness overlap');used.add(c);
 }
}
let total=0,bad=0;
for(const [g,R] of G)for(const [v,d,s] of R){total++;
 const x=V.map(([c,a])=>{const b=shift(v,s,c);if(b!==0&&b!==(a===1?1:-1))throw Error('sign');return b;});
 if(d>80){bad++;if(!x.some(Boolean))throw Error('missed bad option');}
}
if(W.length!==24||V.length!==24||bad!==4147||total!==6698)throw Error('ledger');
function bank(h){
 if(h<2||h>23)throw Error('range');const E=[];
 for(let i=0;i<24;i++)for(let j=i+1;j<24;j++){
  const s=Math.min(j-i,24-(j-i));
  if(s<=Math.floor(h/2)||(h%2&&s===12))E.push([V[i][0],V[j][0]].sort((a,b)=>a-b));
 }
 if(E.length!==12*h)throw Error('edges');return E;
}
```

This determines a finite fixed-bank frontier, not the adaptive frontier at row 80 or an infinite prime result.
