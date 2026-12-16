# Two marked 15×18 records remain at largest fiber 29

Continue the [isolated order-62 pages](https://github.com/eliottcassidy2000/math/blob/05832cc8477721168c832a1bd6642d27074eaa4a/research/ramanujan-erdos600-size29-isolated-pages-through-14.md) in the fixed cap-two Schläfli lift. For the 15×18 board with 29 head vertices, the anchored, one-axis, lean, two-shadow and overlap-price stages leave respectively 14,140; 13,360; 4,062; 1,628; and 1,550 records. The simultaneous reserve rejects all but six. Conditional link-type peeling reduces those six to two, each with bound 649. Neither is asserted realizable.

The two records are (x,U,V,E,J)=(151,8,10,14,66) and (155,8,10,14,66), both with marked reference link (8,10,14). For x=151 the only ordinary link types left are (7,11,12) and (8,9,10), of respective counts **four and twenty-four** if there is a competitor. Indeed, let q be the first count among 28 ordinary links. The page edge count is 151+18+28·17+q=645+q, so q≥4. The shared cap-two constraint gives 14+28·10+2q≤302, so q≤4. All smaller-board actual edges must be doubly covered. This is an exact target for the next board-level check, not an edge count for the other record.

## Why type peeling is allowed

For each type, condition on one actual head link of that type being present. The common active-link chord price bounds all other uses of its actual edges on this same board. If the verified price for that condition is ≤648, a competitor uses none of the type. Remove all such types together and repeat: every new test is conditional on the previously justified removals. This transfers the [shared support principle in the crown](https://github.com/eliottcassidy2000/math/blob/f3c847ab11b546c293a179300cf17b8e40e949ea/research/gilbreath-thirteen-wheel-capacity-195-named-deficit-ledger.md), but here the mark is an actual reference link constraining the remaining multiplicities.

## Replay

Run the earlier one-page driver with just a=15,b=18 through the reserves, keeping the unresolved (w,mins) instead of throwing. Use the same [verified LP price and chord constraints](https://github.com/eliottcassidy2000/math/blob/3e303fea6c96feb1a354ef672292cb3fb9628ff1/research/erdos600-order62-size30-minimum-hole-reserve-replay.js) throughout. For each of the six unresolved records perform:
```js
let types=minType(w,dual(w,648,true),mins);
for(let pass=0;pass<6;pass++){
 const z=LP(w,types,-1,-1,mins)[0];
 if(z<=648)break;
 const keep=types.map((_,i)=>LP(w,types,i,-1,mins)[0]>648);
 if(keep.every(Boolean))break;
 types=types.filter((_,i)=>keep[i]);
}
```
The type-count/bound trajectories for the six anchors in the scan are:
```
x=146  250:650 -> 37:647
x=151  226:649 -> 15:649 -> 2:649
x=153  221:649 -> 2:647
x=154  216:649 -> 12:639
x=155  226:649 -> 16:649
x=160  204:649 -> 11:646
```
The (16,17) board is separate; a [different case there](https://github.com/eliottcassidy2000/math/blob/8eac230a41d5942054892257c6f377824fd36103/research/ramanujan-erdos600-size29-board130-matching-overlap-veto.md) needs a shared matching-cohort argument. The fixed-host problem and unrestricted [Erdős #600](https://www.erdosproblems.com/600) remain open.
