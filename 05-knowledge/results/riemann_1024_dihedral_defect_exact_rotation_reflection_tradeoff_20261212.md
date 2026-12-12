# The 1,000-state dihedral mismatch has an exact weighted price

2026-12-12. This refines the [C5-equivariant 1,000+24 split](https://github.com/eliottcassidy2000/math/blob/893ed740aa6737fbc69deaf3ebdc6349c043bc66/05-knowledge/results/littlewood_1024_power_family_tournament_cube_and_elliptic_89_clock_20261212.md) and Heraclitus's reflection fixed-point observation. The comparison is between the 1,000 nonregular five-port tournaments and the 1,000 ordered triples of the ten unoriented edges. Fix a pentagon rotation r. On the tournament side s is a pentagon reflection *with converse*; on the ordered-triple side s acts by ordinary reflection on each edge and does not permute the three factors.

For a bijection f between the two carriers, let R and S count the points where it fails to commute with r and s respectively. **For any real weight λ≥0,**
```
min_f (S + λR) = min{240, 48+96λ}.
```
In particular exact rotation costs 240 reflection failures; allowing rotation defects reduces the least *total* generator cost to **144=96+48**. Attaining the lowest possible reflection cost 48 requires at least 96 rotation defects.

## The two orbit decompositions

No nonregular five-port tournament is fixed by a nonidentity rotation: an invariant orientation is determined by its circulant difference mask and is regular. The same absence of fixed points holds for a single edge and hence for every ordered triple. The 1,000 tournaments have 56 reflection-fixed points: a double transposition with converse fixes 2 individually restored edge bits and 4 paired edge bits, giving 64, of which eight are regular. Ordinary reflection on the ten edges fixes two edges, giving eight fixed triples. Consequently the tournament side has 56 self-reflecting C5 cycles and 72 pairs of C5 cycles; the triple side has 8 self-reflecting C5 cycles and 96 pairs. Each self-reflecting cycle has one fixed point for s; a pair has none.

## The lower bound pays for fragmentation

Of the 56 source points fixed by s, at least 48 must map to a point not fixed by s. Hence S≥48. Call a source rotation orbit intact if f commutes with r at all five of its points. A nonintact orbit breaks at least two rotation relations: if four consecutive advances agree, following them already maps the whole cycle in cyclic order, and the fifth agrees too.

At most eight intact self-reflecting source cycles map to self-reflecting target cycles. An intact self-reflecting source cycle that maps to one half of a target pair fails reflection at **every** point. Indeed f(sx) stays in its target cycle while s(f(x)) lies in the other. Its fixed point is already included in the 48 fixed-point mismatches; the other four points are extra. There are at least 48−floor(R/2) such intact cycles if that number is positive. Therefore
```
S ≥ 48 + 4·max(48−floor(R/2),0),
and in particular S+2R ≥ 240.
```
These two supporting inequalities imply the claimed weighted lower bound for any λ.

## Exact local repair and sharpness

First match the eight common self-reflecting cycles and the 72 common paired orbits equivariantly. Distribute the remaining 48 source cycles in pairs against the 24 remaining target paired orbits. A local block has coordinates (b,i) with b∈{0,1}, i mod 5. Rotation adds one to i on both sides; source reflection fixes b and sends i→−i, and target reflection flips b and sends i→−i. An intact identification has (R,S)=(0,10). Alternatively use
```
f(b,i) = (b,i) for i=0,1,2;
f(b,i) = (1−b,i) for i=3,4.
```
The only rotation failures are at phases 2 and 4 on both cycles, for R=4. The only reflection failures are the two source fixed points at phase zero, for S=2. Choosing the repair on k of the 24 blocks gives (R,S)=(4k,240−8k). In particular both supporting endpoints are attained, yielding the weighted optimum. The integer frontier between these endpoints is given below.

The count 24 in the arithmetic identity is also exactly the number of defective blocks in this comparison. Repairing the reflection on one block requires cutting two rotation seams on each of its two source cycles. It is a finite transport cost between marked coordinates, not an inference that the integer identity itself supplies a dihedral isomorphism.

## The full integer budget curve

In fact the four-step staircase is sharp. With a budget b on rotation failures,
```
minimum S = max(48, 240−8 floor(b/4)).
```
The local repair attains it. For budgets 4k and 4k+1 the previous lower bound suffices. Now take b=4k+2 or 4k+3 below 96, and suppose S<240−8k. The previous bound forces exactly 2k+1 fragmented self-reflecting source cycles; each uses at least two rotation failures. All other source cycles must be intact, and at most one of those fragments can use more than two rotation failures. The reflection lower bound leaves room for at most three extra failures above 48 plus the four nonfixed failures per intact source cycle sent into a target pair.

All eight target self-reflecting cycles must therefore be filled by intact self-reflecting source cycles: otherwise the minimum number of mismatched intact cycles increases by one and spends four additional failures. Similarly each intact source pair of cycles must match a target pair equivariantly under reflection. On either intact source cycle its reflection equation is anti-equivariant on both sides under rotation, so if it fails anywhere it fails at all five points of that cycle. This would already exceed the available slack.

There are now an odd number (2k+1) of unoccupied target rotation cycles, all in target reflection pairs. At least one target pair has only one unoccupied cycle. Its five positions must come from fragments, and reflection fails at each: the reflected position is in the occupied half, while the source reflection never leaves its own fragmented source cycle. Nonfixed failures in the fragmented source are counted in pairs (if reflection fails at x it fails at sx), so there can be at most two such failures without exhausting the slack. At least three of those five positions would therefore have to be images of **fixed** source points.

That is impossible. An ordinary two-cut fragment sending its fixed point to this unoccupied half cannot preserve reflection at all its nonfixed points: if it did, none of those four could map to the unoccupied half, and both cuts would abut its single fixed point. The remaining four consecutive phases would then lie in one other target cycle, where every one fails reflection because the target reflection swaps cycles. Thus at most one fragment with a pair of extra failures and at most one exceptional fragment with a third rotation cut can place their fixed points there. At most two source fixed points, not the required three. This proves the missing two budget residues.

## Replay of fixed points and the local block

```js
const E=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);
function edge(mask,i,j){
 return i<j?(mask>>E.findIndex(([a,b])=>a===i&&b===j)&1):1-edge(mask,j,i);
}
const rd=i=>(5-i)%5;
let a=0,b=0;
for(let m=0;m<1024;m++){
 if(!E.every(([i,j])=>edge(m,i,j)!==edge(m,rd(i),rd(j))))continue;
 a++;
 const reg=[0,1,2,3,4].every(i=>[0,1,2,3,4].reduce((d,j)=>d+(j===i?0:edge(m,i,j)),0)===2);
 if(reg)b++;
}
if(a!==64||b!==8)throw Error([a,b]);
const r=i=>Math.floor(i/5)*5+(i+1)%5;
const sa=i=>Math.floor(i/5)*5+(5-i%5)%5, sb=i=>(1-Math.floor(i/5))*5+(5-i%5)%5;
const f=i=>i%5<=2?i:(i+5)%10;
let R=0,S=0;
for(let j=0;j<10;j++){R+=+(f(r(j))!==r(f(j)));S+=+(f(sa(j))!==sb(f(j)));}
if(R!==4||S!==2)throw Error([R,S]);

```
