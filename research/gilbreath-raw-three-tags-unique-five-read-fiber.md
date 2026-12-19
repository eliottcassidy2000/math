# Every three-color raw-span tag has the same five-read obstruction

For the [width-seven raw-span audit](https://github.com/eliottcassidy2000/math/blob/c7d134014178b848a97841c9440c2e4a820defc6/research/gilbreath-width-seven-raw-physical-span-two-independent-errors.md) with one wrong direction, one independent wrong fresh bit and only second bits, the optimum over three-symbol tags on wheel templates is **five simultaneous fresh reads**. The earlier five-read upper bound is optimal no matter how the three raw-span symbols are assigned.

The graph on raw spans with an edge whenever an unlike-label pair has direction distance ≤2 and second-bit distance <3 is the 22-edge graph of the cited replay. A valid tag must properly color it, since both ends then fit a common direction report and even all fresh bits cannot correct one lie. There are 48 proper colorings with the color of 28 fixed to zero. Every such coloring gives the same color to **40, 44 and 52**. Here is an exact independent replay of that finite implication using the full edge list:
```js
const E=[[42,46],[50,54],[38,42],[44,48],[36,40],[48,52],[32,36],[30,34],
 [48,56],[46,54],[42,50],[40,48],[36,44],[44,56],[42,54],[30,42],[36,48],
 [52,56],[34,42],[30,38],[38,50],[28,36]];
const V=[...new Set(E.flat())].sort((a,b)=>a-b),C={};let count=0;
function go(i){
 if(i===V.length){count++;if(C[40]!==C[44]||C[44]!==C[52])throw C;return;}
 for(let j=0;j<(i===0?1:3);j++){
  C[V[i]]=j;
  if(E.every(([a,b])=>C[a]===undefined||C[b]===undefined||C[a]!==C[b]))go(i+1);
 }
 delete C[V[i]];
}
go(0);if(count!==48)throw count;
```

Now the half-gap words 2154323, 4354321 and 6354323 have respectively raw spans 40,44,52, and first-hot labels 2, none, 1. They have the same parity tape. All fit the reported direction log 020002201111011201102 (negative,tie,positive coded 0,1,2), with at most one change each. In the fresh second-bit register their row-major bit masks (lowest bit at the first cell) are respectively 214458481, 306, 499. These values can be replayed by iterating absolute differences and recording bit 1 of each integer height. Thus this report has three different labels under *every* valid three-color tag.

If a simultaneous bank has Q binary cells, each cell separates at most two of the three pairs. Correcting one fresh lie needs distance at least 3 for all three pairs, giving 2Q≥9 and hence Q≥5. Together with the cited upper bound this proves equality. The witnesses are admissible wheel words; not all three are verified consecutive-prime windows. This argument is for a simultaneous selected bank and does not lower-bound adaptive strategies or resolve Gilbreath at prime 2.
