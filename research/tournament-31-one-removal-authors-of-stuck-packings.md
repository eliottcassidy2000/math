# One-removal repairs at 31 sites: 240 unique and 60 double targets

For the [single-clock one-short census](https://github.com/eliottcassidy2000/math/blob/bd32fb3bffaed3c719a2414c1e76ba34f3deed2f/research/tournament-31-one-short-progression-repair-census.md), exactly 300 translation classes lie one removal from a maximum. Of these, **240 have one nearest labeled maximum and 60 have two**, with the physical position of the short packing fixed. The proof is the same exhaustive inverse replay: in the accumulator, replace `if(best===7)result.tails[ties]` by `if(best===1)result.tails[ties]`. The result is `{"1":240,"2":60}`. This counts 360 incidences between translation-normalized short packings and a chosen nearest maximum.

The [local detour witness](https://github.com/eliottcassidy2000/math/blob/c5da4a1202fdb7d6756db06c5ad8fcf856ed10c5/research/tournament-mersenne-one-short-all-odd-extender-count-and-stuck-family.md) has an additional finite uniformity. In that paper's `stuck(m,p)` replay, all normalized rainbow orders at m=5,7,9 have exactly 3m admissible marked detours (15,21,27). Replace the final witness loop by the following loop. This is a finite computation, not a proof of the all-length detour count.

```js
for(const [m,expected] of [[5,24],[7,720],[9,40320]]){
 let checked=0;
 function visit(a,left){
  if(!left.length){
   if(stuck(m,a).length!==3*m)throw Error("wrong detour count "+a);
   checked++;return;
  }
  for(const x of left)visit([...a,x],left.filter(y=>y!==x));
 }
 visit([0],Array.from({length:m-1},(_,i)=>i+1));
 if(checked!==expected)throw Error("order enumeration");
}
```

At m=5 this accounts for *all* 360 incidences above. Indeed each of the 24 normalized maxima supplies 15 distinct detours. For a fixed maximum the new short packing and its symmetric difference determine the inserted triangle, and that triangle contains exactly one old leave edge because the detour uses only one old rainbow edge and its third vertex is off the rainbow. Thus two detours from the same maximum cannot give the same incidence. Two distinct normalized maxima cannot give translation-equivalent incidences, because their step-one starts are both pinned. Since 24·15=360, no other one-removal mechanism occurs at this size. This does not classify repairs at larger costs or larger clocks.
