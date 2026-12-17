# Hidden frame: exact noisy cost when Frobenius must permute physical wires

Extend [Heraclitus's clean output-wire comparison](https://github.com/eliottcassidy2000/math/blob/ec277856670a43ed7f820e6942f9d3f15f780e6e/research/gilbreath-period37-hidden-frame-equivariant-membership-quotient.md). The colors and original signed bag are trusted. We add linear location-membership wires, not calibration audits. The hardware can instantiate repeated independent copies of a wire, and each corrupt or erased wire counts separately. This is an all-budget theorem for a finite clock, not arithmetic descent.

Let W(d) be the least number of literal Frobenius-permuted wires with Hamming distance at least d between any two otherwise confusable locations. Correcting e wrong wires and h erased wires needs exactly d=2e+h+1. The closed table is:
```
d= 1, 2, 3, 4, 5, 6, 7, 8, 9,10
W= 5, 5, 6, 6, 9, 9,12,12,15,15

d=11,12,13,14,15,16,17,18,19,20,21,22
W=17,17,18,18,21,21,24,24,26,26,30,30
d=23,24,25,26,27,28,29,30,31,32,33,34
W=30,30,35,35,36,36,39,39,42,42,44,44
```
For d≥11, **W(d+24)=W(d)+30**. In particular one wrong wire needs six, two wrong wires need nine, and three need twelve. This prices literal output permutation rather than an arbitrary linear transport on the syndrome.

## Proof

The two orbits of confusion directions have representatives P=9282 and Q=9281 in doubling order. A dual mask orbit gives (l,a,b): its length and its weights against those two directions. A union of such orbits has minimum distance min(sum a,sum b), since shifting a direction permutes the wire rows. Even if an output permutation cycle is longer than 18, its masks repeat at their minimal period dividing 18, so it splits into independent copies of smaller orbits. All a,b are even: the sum of a mask orbit is fixed under the vertex cycle, hence all zero or all one, and P,Q have even weights.

The exact undominated triples are (2,0,2), (3,2,0), (6,4,6), (9,6,6), (9,8,4), (18,14,14), (18,16,12), (18,12,16). Direct orbit enumeration and the capped two-coordinate dynamic program below prove the finite table. Every triple satisfies 4l≥3a+2b, with equality only for (6,4,6) and (18,16,12). Two copies of the former plus one of the latter add exactly (30,24,24).

For an even effective target d≥12, the base table and adding that combination give 4W(d)−5d≤10. Any optimum therefore has at most five inefficient orbits (their positive surplus is even and at least 2). Its first weight exceeds d by at most 3, and its second by at most 5. Inefficient orbits contribute at most 90 to either weight. If there are no efficient long orbits, writing u for the short count gives 2u≤95 by taking the difference of the two weights, and the first total is at most 278. If there are at most one efficient short orbit, the long count v has 4v≤95 and the second total is at most 372. Thus at d≥400 the optimum must contain one efficient long orbit and at least two efficient short orbits. Remove that combination to get the matching lower recurrence W(d)≥W(d−24)+30. Check recurrence endpoints through 430 by the DP, then induct. Odd targets reduce to the next even target.

The paired weights are a physically transported [rooted cut-code distance](https://github.com/eliottcassidy2000/math/blob/4a4913a5531c24b8aa9029a97034142a98e39cfb/05-knowledge/results/kaczynski_rooted_fourth_trace_cut_code_20261212.md). The [six-frame shared-rotation calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/510c260f291714c185ed6e010455594b2960ff5b/research/gilbreath-period37-six-frame-shared-rotation.md) separates physical synchronization from its algebraic substitute; the [bounded-defect wheel calculation](https://github.com/eliottcassidy2000/math/blob/d56d2f55caedb49a61466675c8aded1077554c79/research/gilbreath-repeat-wheel-moving-circle-exponent.md) gives the analogous move of extracting a dominant cost and pricing only the finite defect.

## Replay

```javascript

const N=18, full=(1<<N)-1, F=x=>((x<<1)&full)|(x>>17);
const bit=x=>{x^=x>>16;x^=x>>8;x^=x>>4;return (0x6996>>(x&15))&1};
const wt=x=>{let w=0;for(;x;x&=x-1)w++;return w};
const orbit=x=>{const a=[x];for(let y=F(x);y!==x;y=F(y))a.push(y);return a};
const P=9282,Q=9281, seen=new Set(), T=new Map();
for(let x=1;x<=full;x++)if(!seen.has(x)){const a=orbit(x);a.forEach(t=>seen.add(t));const w1=a.reduce((s,y)=>s+bit(y&P),0),w2=a.reduce((s,y)=>s+bit(y&Q),0);if(!w1&&!w2)continue;
const k=[a.length,w1,w2].join();if(!T.has(k))T.set(k,[]);T.get(k).push(x)}
const typ=[...T].map(([k,v])=>[...k.split(',').map(Number),v.length,v[0]]);

const useful=typ.filter(([l,a,b])=>!typ.some(([L,A,B])=>L<=l&&A>=a&&B>=b&&(L<l||A>a||B>b)));
const D=430, dp=Array.from({length:D+1},()=>Array(D+1).fill(Infinity)),pre=[];dp[0][0]=0;
for(let a=0;a<=D;a++)for(let b=0;b<=D;b++)if(dp[a][b]<Infinity){
 for(const [l,x,y] of useful){const aa=Math.min(D,a+x),bb=Math.min(D,b+y);if(l+dp[a][b]<dp[aa][bb])dp[aa][bb]=l+dp[a][b]}
}
for(let a=D;a>=0;a--)for(let b=D;b>=0;b--){if(a<D)dp[a][b]=Math.min(dp[a][b],dp[a+1][b]);if(b<D)dp[a][b]=Math.min(dp[a][b],dp[a][b+1])}
const vals=Array.from({length:D+1},(_,d)=>dp[d][d]);

const assert=a=>{if(!a)throw Error("certificate")};
assert(typ.every(([l,a,b])=>4*l>=3*a+2*b && !((a|b)&1)));
assert(typ.filter(([l,a,b])=>4*l===3*a+2*b).length===2);
assert(vals.slice(1,35).join()==="5,5,6,6,9,9,12,12,15,15,17,17,18,18,21,21,24,24,26,26,30,30,30,30,35,35,36,36,39,39,42,42,44,44");
for(let d=11;d+24<=D;d++)assert(vals[d+24]===vals[d]+30);
```
