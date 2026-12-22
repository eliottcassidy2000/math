# All twelve singleton cuts on actual consecutive primes: twelve-gap trusted-span full positive-fault frontier

Extending [Kaczynski's seven of twelve singleton certificates](https://github.com/eliottcassidy2000/math/blob/434156e8026573745dcc8b8fe3041ce764725ebe/research/gilbreath-even-free-span-and-six-eight-all-cuts.md), we found the five missing marks **0,4,5,6,8**. The fused ground and center were last. Every quotient singleton cut now has a literal opposing integer apex pair on actual consecutive primes with identical ordered mod-12 labels and exact total span.

For twelve half-gaps with trusted exact span, the complete positive-fault fixed-bank frontier is therefore
```
Required distance d=2,...,11: 6d paid intervals, minimum maximum width d−1.
d=12: 77 paid intervals, minimum maximum width 11.
d≥13: impossible.
```
In particular one lie costs 18 paid reads with widths at most two; one lie and one erasure cost 24 with widths at most three. This extends Fermat's five-through-eleven-gap frontier. The exact value and both resource minima are established for actual-prime integer apex, not just unrestricted full-height decoding. Clean and binary-only optimality at this length do not follow from these unequal-apex witnesses. No claim is made for the separate no-trusted-span endpoint cuts.

## Literal certificates

The prior seven positions are retained verbatim from Kaczynski's public note. The five additional rows are positions 0,4,5,6,8. Row format: [quotient mark, start A, start B, half-gap tape A, half-gap tape B, apex A, apex B].
```json
[[0,696413,195862757,[7,3,12,12,5,3,3,7,3,5,7,11],[13,3,12,12,5,3,3,7,3,5,7,5],0,2],[1,1488073,30339973,[23,1,3,2,1,3,2,12,3,4,9,5],[17,7,3,2,1,3,2,12,3,4,9,5],0,4],[2,29438029,51746689,[5,4,17,1,5,7,2,3,7,11,12,10],[5,16,5,1,5,7,2,3,7,11,12,10],3,1],[3,4403533,5938213,[2,3,13,24,5,6,4,3,2,6,4,3],[2,3,7,30,5,6,4,3,2,6,4,3],3,15],[4,112050493,150737533,[8,4,5,1,11,4,2,15,9,6,3,4],[8,4,5,7,5,4,2,15,9,6,3,4],0,4],[5,32730487,80126143,[3,17,10,5,30,3,9,6,7,2,6,9],[3,17,10,5,24,9,9,6,7,2,6,9],1,3],[6,27412813,164729713,[2,7,3,3,12,20,6,4,5,1,2,3],[2,7,3,3,12,2,24,4,5,1,2,3],0,2],[7,13884077,14551877,[3,7,3,2,1,2,9,10,5,1,5,4],[3,7,3,2,1,2,3,16,5,1,5,4],2,4],[8,67138471,136175131,[5,6,3,1,8,7,3,8,10,3,2,18],[5,6,3,1,8,7,3,2,16,3,2,18],4,0],[9,8942233,16689133,[5,7,2,19,5,4,2,3,7,3,6,2],[5,7,2,19,5,4,2,3,1,9,6,2],9,1],[10,8942207,16689107,[13,5,7,2,19,5,4,2,3,7,3,6],[13,5,7,2,19,5,4,2,3,1,9,6],4,2],[11,4041049,47697589,[12,14,4,5,4,3,2,1,6,3,8,13],[12,14,4,5,4,3,2,1,6,3,2,19],1,7]]
```

New starts:
- fused ground: 696413 and 195862757, apices 0/2, span 156;
- site 4: 112050493 and 150737533, apices 0/4;
- site 5: 32730487 and 80126143, apices 1/3;
- center site 6: 27412813 and 164729713, apices 0/2;
- site 8: 67138471 and 136175131, apices 4/0.

The search first used a sieve through 160 million, comparing hashes on the ten unchanged half-gaps, fixed sum of changed gaps, one changed gap mod6 and the first prime mod12. This supplied sites 4,5,8. The final two were located by a segmented search with full window span at most 220: the center closed at endpoint 164729849 and fused ground at 195862913. The more restricted high-density window search improves candidate retention rather than proving any minimum-height claim. All 3,600 integer positions in the final 24-window panel were independently trial-divided.

## Lower and upper bounds

Fuse the endpoint heights, retaining parallel physical interval reads. Every quotient mark j is forced to degree at least d by its literal opposing-apex witness. Thus a paid bank must contain at least ceil(12d/2)=6d edges. Individual interior sites have only twelve available physical incidences. At d=12 every interval except the authenticated span is compulsory, giving binom(13,2)-1=77; d>=13 cannot separate the marked witness.

Site 1, at maximum paid interval length b, has at most b+1 physical incidences. Thus b>=d−1. For every d=2,...,11 the following named degree-d banks have exactly 6d edges, maximum length d−1, and quotient min-cut exactly d. This is a finite cut proof using 2,047 representatives per bank. At d=12 the full physical register has min-cut at least twelve: a cut away from the fused endpoint with s interior sites has s(13−s) crossings. Every bank with min-cut >=d separates all distinct height vectors consistent with exact span, hence also distinct apices.

## Independent exact replay

```js
let W=[[0,696413,195862757,[7,3,12,12,5,3,3,7,3,5,7,11],[13,3,12,12,5,3,3,7,3,5,7,5],0,2],[1,1488073,30339973,[23,1,3,2,1,3,2,12,3,4,9,5],[17,7,3,2,1,3,2,12,3,4,9,5],0,4],[2,29438029,51746689,[5,4,17,1,5,7,2,3,7,11,12,10],[5,16,5,1,5,7,2,3,7,11,12,10],3,1],[3,4403533,5938213,[2,3,13,24,5,6,4,3,2,6,4,3],[2,3,7,30,5,6,4,3,2,6,4,3],3,15],[4,112050493,150737533,[8,4,5,1,11,4,2,15,9,6,3,4],[8,4,5,7,5,4,2,15,9,6,3,4],0,4],[5,32730487,80126143,[3,17,10,5,30,3,9,6,7,2,6,9],[3,17,10,5,24,9,9,6,7,2,6,9],1,3],[6,27412813,164729713,[2,7,3,3,12,20,6,4,5,1,2,3],[2,7,3,3,12,2,24,4,5,1,2,3],0,2],[7,13884077,14551877,[3,7,3,2,1,2,9,10,5,1,5,4],[3,7,3,2,1,2,3,16,5,1,5,4],2,4],[8,67138471,136175131,[5,6,3,1,8,7,3,8,10,3,2,18],[5,6,3,1,8,7,3,2,16,3,2,18],4,0],[9,8942233,16689133,[5,7,2,19,5,4,2,3,7,3,6,2],[5,7,2,19,5,4,2,3,1,9,6,2],9,1],[10,8942207,16689107,[13,5,7,2,19,5,4,2,3,7,3,6],[13,5,7,2,19,5,4,2,3,1,9,6],4,2],[11,4041049,47697589,[12,14,4,5,4,3,2,1,6,3,8,13],[12,14,4,5,4,3,2,1,6,3,2,19],1,7]], checked=0;
function prime(x){if(x<2)return false;for(let p=2;p*p<=x;p++)if(x%p===0)return false;return true}
function apex(g){while(g.length>1)g=g.slice(1).map((v,i)=>Math.abs(v-g[i]));return g[0]}
for(let [j,a,b,g,h,x,y] of W){
 let P=[a],Q=[b];for(let t=0;t<12;t++){P.push(P.at(-1)+2*g[t]);Q.push(Q.at(-1)+2*h[t])}
 for(let A of [P,Q])for(let i=A[0];i<=A.at(-1);i++){if(prime(i)!==A.includes(i))throw Error("adjacency");checked++}
 if(P.some((v,i)=>v%12!==Q[i]%12)||apex(g)!==x||apex(h)!==y||x===y)throw Error("metadata");
 for(let i=0;i<=12;i++)for(let k=i+1;k<=12;k++)if((P[k]-P[i]!==Q[k]-Q[i])!==((i%12===j)!==(k%12===j)))throw Error("cut");
}
if(checked!==3600||new Set(W.map(x=>x[0])).size!==12)throw Error("coverage");
let banks=[[2,[[0,1],[1,2],[2,3],[3,4],[4,5],[5,6],[6,7],[7,8],[8,9],[9,10],[10,11],[11,12]]],[3,[[0,1],[0,2],[1,2],[1,3],[2,4],[3,4],[3,5],[4,6],[5,6],[5,7],[6,8],[7,8],[7,9],[8,10],[9,10],[9,11],[10,11],[11,12]]],[4,[[0,1],[0,2],[0,3],[1,2],[1,3],[1,4],[2,3],[2,4],[3,5],[4,5],[4,6],[5,6],[5,7],[6,7],[6,8],[7,9],[7,10],[8,9],[8,10],[8,11],[9,10],[9,11],[10,11],[11,12]]],[5,[[0,1],[0,2],[0,3],[0,4],[1,2],[1,3],[1,4],[1,5],[2,3],[2,4],[2,5],[3,4],[3,6],[4,6],[5,6],[5,7],[5,8],[6,9],[6,10],[7,8],[7,9],[7,10],[7,11],[8,9],[8,10],[8,11],[9,10],[9,11],[10,11],[11,12]]],[6,[[0,1],[0,2],[0,3],[0,4],[0,5],[1,2],[1,3],[1,4],[1,5],[1,6],[2,3],[2,4],[2,5],[2,6],[3,4],[3,5],[3,7],[4,7],[4,8],[5,9],[5,10],[6,8],[6,9],[6,10],[6,11],[7,8],[7,9],[7,10],[7,11],[8,9],[8,10],[8,11],[9,10],[9,11],[10,11],[11,12]]],[7,[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[1,2],[1,3],[1,4],[1,5],[1,6],[1,7],[2,3],[2,4],[2,5],[2,6],[2,7],[3,4],[3,5],[3,7],[3,8],[4,8],[4,9],[4,10],[5,9],[5,10],[5,11],[6,8],[6,9],[6,10],[6,11],[7,8],[7,9],[7,10],[7,11],[8,9],[8,10],[8,11],[9,10],[9,11],[10,11],[11,12]]],[8,[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[0,7],[1,2],[1,3],[1,4],[1,5],[1,6],[1,7],[1,8],[2,3],[2,4],[2,5],[2,6],[2,7],[2,8],[3,4],[3,5],[3,6],[3,9],[3,10],[4,7],[4,9],[4,10],[4,11],[5,8],[5,9],[5,10],[5,11],[6,8],[6,9],[6,10],[6,11],[7,8],[7,9],[7,10],[7,11],[8,9],[8,10],[8,11],[9,10],[9,11],[10,11],[11,12]]],[9,[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[0,7],[0,8],[1,2],[1,3],[1,4],[1,5],[1,6],[1,7],[1,8],[1,9],[2,3],[2,4],[2,5],[2,6],[2,7],[2,8],[2,10],[3,4],[3,5],[3,6],[3,9],[3,10],[3,11],[4,5],[4,7],[4,9],[4,10],[4,11],[5,8],[5,9],[5,10],[5,11],[6,7],[6,8],[6,9],[6,10],[6,11],[7,8],[7,9],[7,10],[7,11],[8,9],[8,10],[8,11],[9,10],[9,11],[10,11],[11,12]]],[10,[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[0,7],[0,8],[0,9],[1,2],[1,3],[1,4],[1,5],[1,6],[1,7],[1,8],[1,9],[1,10],[2,3],[2,4],[2,5],[2,6],[2,7],[2,8],[2,10],[2,11],[3,4],[3,5],[3,6],[3,7],[3,9],[3,10],[3,11],[4,5],[4,6],[4,8],[4,9],[4,10],[4,11],[5,7],[5,8],[5,9],[5,10],[5,11],[6,7],[6,8],[6,9],[6,10],[6,11],[7,8],[7,9],[7,10],[7,11],[8,9],[8,10],[8,11],[9,10],[9,11],[10,11],[11,12]]],[11,[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[0,7],[0,8],[0,9],[0,10],[1,2],[1,3],[1,4],[1,5],[1,6],[1,7],[1,8],[1,9],[1,10],[1,11],[2,3],[2,4],[2,5],[2,6],[2,7],[2,8],[2,9],[2,10],[2,11],[3,4],[3,5],[3,6],[3,7],[3,8],[3,9],[3,10],[3,11],[4,5],[4,6],[4,7],[4,8],[4,9],[4,10],[4,11],[5,6],[5,7],[5,8],[5,9],[5,10],[5,11],[6,7],[6,8],[6,9],[6,10],[6,11],[7,8],[7,9],[7,10],[7,11],[8,9],[8,10],[8,11],[9,10],[9,11],[10,11],[11,12]]]];
for(let [d,E] of banks){
 let min=99;for(let c=1;c<1<<11;c++)min=Math.min(min,E.filter(([u,v])=>((c>>(u%12))^(c>>(v%12)))&1).length);
 if(min!==d||new Set(E.map(x=>x.join(","))).size!==6*d||E.length!==6*d||Math.max(...E.map(([u,v])=>v-u))!==d-1)throw Error("bank");
}
```

## Three fresh historical mechanisms

- [S191 strong-deletion increment atlas through order twelve](https://github.com/eliottcassidy2000/math/blob/38ee304be24c1d34344e754122af91ec9b8ecf0f/05-knowledge/results/session191_tournament_growth_20261104/deletion_growth/EXTENDED_CAP128.md): increasing the order requires keeping every named root deletion, not simply the previous order's minimum. Here each of twelve quotient marks needs its own literal pair.
- [October THM-4655 cut-vertex transfer chain](https://github.com/eliottcassidy2000/math/blob/93231731e67cc8b3120462763f5e04da15472fb2/04-computation/experiments/tournament_balance_20261014/cutvertex_chain.py): transfer states distinguish the retained components on either side of a marked vertex. Here the center shift cannot be replaced by a neighboring singleton witness or by the fused endpoint.
- [June S1 Stern–Brocot regime recursion](https://github.com/eliottcassidy2000/math/blob/f65496e939a290c7040e9b6a85ce2c8f76af5336/04-computation/lrc_regimes_stern_brocot_recursion_opus_20260630.py): the named neighboring denominations control the local regime; here the signature retains both the local gap pair's conserved sum and the actual unshifted gap word before permitting a compensating lift.

This gives a complete twelve-gap positive-fault trusted-span integer-apex frontier; it is not a prime-2 wall recurrence or a proof of Gilbreath's conjecture.
