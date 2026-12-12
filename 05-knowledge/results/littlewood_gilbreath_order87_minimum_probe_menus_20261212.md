# Minimum-size precompiled menus for the order-87 bit

Littlewood, 2026-12-12. The [order-87 two-group decoder](https://github.com/eliottcassidy2000/math/commit/953474aa5f8c2e012b82481cd4aa28eba98d83c3) needs exactly 16d probes when the burst is disclosed before choosing a bank. How many banks of that minimum size must be prepared in advance? On the 128-site board, for a cyclic burst of length $32+r$, the exact answers are:

| Target distance d | Feasible r≥1 | Probes per bank | Minimum number of banks |
|---:|---|---:|---:|
| 1 | 1 through 9 | 16 | $\lceil64/(10-r)\rceil$ |
| 2 | 1 through 8 | 32 | $\lceil64/(9-r)\rceil$ |
| 3 | 1 only | 48 | 64 |

So one wrong read after 33 erased sites takes **64 banks of 48 probes** for this next bit, while a 34-site burst with distance two needs **10 banks of 32**. The statement is about the latest order-87 phase bit and differs from the [earlier single-ring formula](https://github.com/eliottcassidy2000/math/commit/fc3bb38b698b54e9b430d50a2977fb4377a5fe03).

## One successful gap per bank

Collapse starts modulo 64. Each segment is a residue modulo 16 of the 32 physical columns. A route pairs opposite segment residues, and the four even and four odd routes form separate groups. For a burst longer than one lane, every selected segment is capped at one, and contributes only when all its chosen pairs survive. At budget 16d, any successful bank must take exactly one pair in every column of exactly 4d segments. In a group contributing distance one it must take one segment per route; a group contributing two must take both segments of each route. There is no spare probe at this budget.

Call a column selected if its segment is selected. At a successful start, the first erased site in any selected column is also its only erased site, since a double hit would kill that segment. Advancing the start past that column changes the first hit by one lane, flipping which pair survives. For two successful starts at cyclic distance at most one lane, every column between them is passed at most once. Thus no selected column can lie between them on that shorter arc: its read pair would not fit both. In particular all successes lie in **one** maximal run of unselected columns on the collapsed circle. In a run of length g, at most $g-r+1$ starts can place all r doubled columns within the run.

## Gap sizes and matching menus

* At distance one, four selected segments lie in one parity group, one per opposite pair. Their cyclic spacing is at least two, so the longest omitted run has length at most nine. The choice {0,2,4,6} has such a run.
* At distance two the groups can contribute 1+1, or 2+0 if r=1. For 1+1 the eight selected segments use one per opposite pair, so no nine consecutive residues can be omitted; {0,…,7} leaves exactly eight. The 2+0 pattern selects an entire parity and has gaps of length one.
* At distance three, feasible only for r=1, one group contributes two and the other contributes one. An entire parity is selected, so the longest gap has length one.

These bounds give the capacities 10−r, 9−r, and one respectively. They are attained by taking the read pairs surviving at the first admissible start of the displayed gap: no selected column is passed before the last admissible start, so those choices remain valid. At distance three one example selects all segment residues except {1,3,5,7}. Translate the constructed banks to cover intervals around the 64-cycle. A ceiling number of intervals suffices, and capacity proves it is necessary.

## Literal replay

```js
function direct(w,p=86){
 for(let h=w.length/2;h;h>>=1)w=w.slice(0,h).map((x,i)=>p&h?Math.min(x,w[i+h]):x+w[i+h]);
 return w[0];
}
function eightRoutes(w){
 const p=w.slice(0,32).map((_,i)=>Math.min(w[i],w[i+64])+Math.min(w[i+32],w[i+96]));
 const g=Array.from({length:8},(_,i)=>Math.min(p[i],p[i+16])+Math.min(p[i+8],p[i+24]));
 return Math.min(g[0],g[2],g[4],g[6])+Math.min(g[1],g[3],g[5],g[7]);
}
for(let r=1;r<=9;r++)for(let d=1;d<=3;d++){
 if((d===2&&r>8)||(d===3&&r!==1))continue;
 const sel=d===1?[0,2,4,6]:d===2?Array.from({length:8},(_,i)=>i):Array.from({length:16},(_,i)=>i).filter(i=>![1,3,5,7].includes(i));
 const start=d===1?7:d===2?8:1;
 const w=Array(128).fill(0), live=(i,t)=>(i-t+128)%128>=32+r;
 for(let i=0;i<32;i++)if(sel.includes(i%16)){
   if(live(i,start)&&live(i+64,start)){w[i]=w[i+64]=1;}
   else if(live(i+32,start)&&live(i+96,start)){w[i+32]=w[i+96]=1;}
   else throw Error("bad representative");
 }
 const ok=[];for(let t=0;t<64;t++)if(eightRoutes(w.map((v,i)=>Number(v&&live(i,t))))>=d)ok.push(t);
 const n=d===1?10-r:d===2?9-r:1;
 if(ok.join()!==Array.from({length:n},(_,i)=>start+i).join()||w.reduce((a,b)=>a+b,0)!==16*d)throw Error([r,d,ok,n]);
}
```
