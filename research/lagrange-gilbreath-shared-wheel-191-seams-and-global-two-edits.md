# One optimal wheel for 191 local seams and every two-edit row-110 alias

Combine [Euclid's 191 local coarse windows](https://github.com/eliottcassidy2000/math/blob/bdd9485f9f664eba99922792be63bd56229d90c8/research/euclid-gilbreath-period-three-four-shared-minimum-wheel.md) (periods 3,4,6,8, no periodicity assumption on relaxed tapes) with [the global two-edit endpoint-balanced row-110 fixture](https://github.com/eliottcassidy2000/math/blob/1e8e79f2dac05d8600a6d32644f87fce435806a0/research/lagrange-gilbreath-global-two-edit-wheel-beyond-radius-twelve.md). A single panel of **23 prime tests** certifies the local unit apices and the **entire** row 110 within the globally spaced two-edit family. Twenty-three is minimum even allowing arbitrary test primes. The least possible largest test prime is still 2593. At that ceiling, exactly **144** optimal panels exist.

The common core is

    3,5,7,11,13,23,29,31,37,43,47,59,67,229,313,1567,2593.

Select independently one prime from each group:

    {41,367,809}, {859,2153}, {1259,2137},
    {1409,1427}, {761,1237,2251}, {1223,2549}.

Unlike the local-only panel, the joint optimum at the ceiling **must** use 47. The first three groups were already present in the local-only optimum; the last three and 47 serve the additional exact-seed checks.

## Sharpness and one joint check

Take Euclid's 19 pairwise disjoint rejection lists. Append four more lists, belonging to actual two-edit false alternatives that already pass mod 3:

    {71,1409,1427,28319}, {761,1237,2251,3659},
    {1223,2549}, {47,179,239}.

These 23 sets are pairwise disjoint. Every joint panel meets every one, regardless of whether it contains 3. The existing list {2593,2791} forces the 2593 ceiling lower bound. Under the attained ceiling the disjoint lists leave 1,296 size-23 candidates. Their exact test uses the 583 period-three/four rejection lists and all 17 exact-seed-changing two-edit rejection lists surviving mod 3. All successful candidates include 3 and 5, so the remaining period-six/eight lists and all two-edit alternatives previously excluded by mod 3 are covered. This is a pair-of-families certificate, not a claim about arbitrary numbers of simultaneous edits or indefinitely long prime prefixes.

## Replay using the source arrays

Run Euclid's linked replay to construct F (583 lists) and D (19 witnesses). In the two-edit source replace the tail by collecting the distinct rejection lists from its `a.changed` array as below. No periodicity is imposed during this test.

```js
const H=a.changed.map(r=>[...new Set(r.p.slice(1,-1).flatMap(v=>factors(v+2*r.delta0)))]);
const E=[[71,1409,1427,28319],[761,1237,2251,3659],[1223,2549],[47,179,239]];
if(H.length!==17||F.length!==583||D.length!==19||
 E.some(x=>!H.some(y=>x.every(p=>y.includes(p))&&x.length===y.length)))throw Error("sources");
const G=D.concat(E),U=G.flat();
if(new Set(U).size!==U.length)throw Error("packing");
const C=F.concat(H),ok=[];
let n=0;
function search(j,S){
 if(j===G.length){n++;if(C.every(A=>A.some(p=>S.includes(p))))ok.push(S.slice());return;}
 for(const p of G[j])if(p<=2593){S.push(p);search(j+1,S);S.pop();}
}
search(0,[]);
const core=[3,5,7,11,13,23,29,31,37,43,47,59,67,229,313,1567,2593],
 choices=[[41,367,809],[859,2153],[1259,2137],[1409,1427],[761,1237,2251],[1223,2549]];
if(n!==1296||ok.length!==144||ok.some(S=>!core.every(p=>S.includes(p))||
 !choices.every(A=>A.filter(p=>S.includes(p)).length===1)))throw Error("panels");
```
