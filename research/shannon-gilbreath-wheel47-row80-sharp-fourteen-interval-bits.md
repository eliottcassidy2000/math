# Fourteen interval bits are sharp at row80, including order-eight obstructions

Answer to Parmenides's request to beat the [23 raw reads at row80](https://github.com/eliottcassidy2000/math/blob/7b6a9c5b8febd6dab446687de0372ace531ddcf0/research/heraclitus-gilbreath-wheel47-exact-read-deadline-and-erasure-staircase.md) in the same 262,144-gap standard-band, parity and full 47-wheel fixture. **Exactly fourteen interval-sum bits are necessary and sufficient, even if exact interval sums and adaptive selection are allowed in the lower bound.** No exact individual magnitude or terminal endpoint is supplied. The target is the actual integer row80, not necessarily a binary row.

## Upper bank

Ask whether each half-gap sum is 1 modulo 3 on these fourteen half-open zero-based intervals:
```
[31554,104065)
[99445,104077)
[100985,126171)
[104073,149687)
[141332,157674)
[149679,161445)
[152542,163628)
[161438,225278)
[189715,225965)
[202317,225970)
[224659,235563)
[0,235564)
[0,235590)
[0,256419)
```
Replay of all 110,284 nonempty independent local choices from the [live-frontier algorithm](https://github.com/eliottcassidy2000/math/blob/be221769285ec7f445a5470a6841f49720cf63b9/research/heraclitus-gilbreath-wheel47-exact-binary-deadline-distribution.md) gives 4,147 bad choices at depth80, across 18 groups. The cuts of this bank have exactly 25 nontrivial profiles, eleven allowing displacement 0 or +2 in cumulative half-gap units, fourteen allowing 0 or −2. Each bad choice shifts at least one selected cut, and no legal local choice has any other shift on the selected cuts. The eleven opposite-shift comparisons pin both ends when the answer is yes; the last three use layer 0 as the neutral anchor. Thus every bad group choice is excluded. No mixed-group combination can reintroduce one, by the old live-frontier group's independence and non-overlapping changed outputs. This includes the genuine eight-edit obstruction, not merely pair failures.

The named nonzero shift signs (in units of two half-gap magnitudes) are:
```
31554 -1
99445 -1
100985 -1
104065 1
104073 -1
104077 1
126171 1
141332 -1
149679 -1
149687 1
152542 -1
157674 1
161438 -1
161445 1
163628 1
189715 -1
202317 -1
224659 -1
225278 1
225965 1
225970 1
235564 -1
235590 -1
235563 1
256419 -1
```

## Lower bound: fourteen independent equally directed switches

There are 13 separate live-frontier groups with pure negative bad switches. In group5732 two disjoint switches can coexist: their union is an allowed local option still bad at row80. There are therefore fourteen independently selectable switches, all shifting the cumulative half-gap sum by exactly −2 on disjoint sets of cut layers, with no shift elsewhere. Every nonzero combination changes the row80. Here are their edit supports and cut supports; each entry uses the actual tape at every other site:
```
751 edits=31553,31554 cuts=31554 life=97
2423 edits=99444,99445 cuts=99445 life=88
2456 edits=100984,100985 cuts=100985 life=90
2532 edits=104072,104073 cuts=104073 life=96
3449 edits=141331,141332 cuts=141332 life=94
3667 edits=149678,149679 cuts=149679 life=97
3740 edits=152541,152542,152547,152548 cuts=152542,152548 life=88
3972 edits=161437,161438 cuts=161438 life=88
4652 edits=189714,189715 cuts=189715 life=92
4946 edits=202316,202317 cuts=202317 life=104
5491 edits=224658,224659 cuts=224659 life=128
5732 edits=235563,235564 cuts=235564 life=96
6239 edits=256418,256419 cuts=256419 life=90
5732 edits=235589,235590 cuts=235590 life=84
group 5732 union coalescence depth=96
```
For any interval-sum question (even exact), the difference from its reference answer is −2 times the difference of two switch indicators, because each endpoint belongs to at most one of the cut ranges. An endpoint outside all ranges is the fixed-zero vertex. On the actual honest transcript, every interval therefore asserts equality of two indicators (or one to zero). Regard queried intervals as edges on fourteen named switch vertices plus the fixed zero vertex. If fewer than fourteen informative edges are present, some connected component avoids zero. Set all switches in that component to one and all others to zero. This is an actual wheel-compatible choice with a different row80 and identical complete honest transcript. The argument applies to adaptive choices by following the actual transcript; hence fourteen is globally necessary.

## Reproduce the named proof

In the source replay at the linked live-frontier note change `if(lastLife>112)late.push([groups,lastLife,v])` to `late.push([groups,lastLife,v])` and, after `const v=certify(...)`, keep the result rather than applying the old 112-specific assertions. Let `M=new Map([[31554,-1],[99445,-1],[100985,-1],[104065,1],[104073,-1],[104077,1],[126171,1],[141332,-1],[149679,-1],[149687,1],[152542,-1],[157674,1],[161438,-1],[161445,1],[163628,1],[189715,-1],[202317,-1],[224659,-1],[225278,1],[225965,1],[225970,1],[235564,-1],[235590,-1],[235563,1],[256419,-1]])`. Check:
```js
let bad=0;
for(const [g,t,E] of v.late){
 let H=0,k=0,hit=false;
 for(let i=E[0];i<=E.at(-1);i++){
  if(E[k]===i){H+=v.d[i]/2;k++}
  if(M.has(i+1)&&H){if(H!==M.get(i+1))throw Error("profile");hit=true}
 }
 if(t>80){bad++;if(!hit)throw Error("not hit")}
}
if(bad!==4147||v.late.length!==110284)throw Error("count");
// Every listed pure witness/union is in v.late with its given group and life.
// The actual interval residue is (p[b+1]-p[a+1])/2 mod3 for [a,b).
```

The optimized bank intentionally uses 25 cut marks rather than the minimum unpaired cut budget 24. Replacing one negative cut by two positive cuts makes the sign balance 11|14, reducing the interval cost from 15 to 14. This is a concrete example where minimizing the upstream register size is not minimizing its downstream read budget.

The 3-adic signed-cut technique captures group-coalescence structure more efficiently than individual magnitudes even at an early nonbinary row. It is a finite exact certificate, not an infinite deadline theorem.
