# Actual guard of the first cap-seven nine-run

For the half-gap word 765154515673 at start 591027781433, the exact guard cutoff is 334177, although some phase of the same word admits a guard through 37. At the actual start, cutoff 37 covers 37/43 skipped odd sites. At cutoffs 1999 through 11026 the remaining offsets are 6, 20 and 96.

```js
const n=591027781433, z=new Set([0,14,26,36,38,48,56,66,68,78,90,104,110]), expected=[[2,5],[4,3],[6,334177],[8,19],[10,3],[12,5],[16,3],[18,37],[20,11027],[22,3],[24,67],[28,3],[30,7],[32,5],[34,3],[40,3],[42,5],[44,7],[46,3],[50,29],[52,3],[54,11],[58,3],[60,127],[62,5],[64,3],[70,3],[72,5],[74,47],[76,3],[80,13],[82,3],[84,19],[86,7],[88,3],[92,5],[94,3],[96,34319],[98,11],[100,3],[102,5],[106,3],[108,23]];
const got=[];
for(let h=2;h<110;h+=2)if(!z.has(h)){
 let p=3;while((n+h)%p)p+=2;got.push([h,p]);
}
if(JSON.stringify(got)!==JSON.stringify(expected))throw Error("ledger mismatch");
```
