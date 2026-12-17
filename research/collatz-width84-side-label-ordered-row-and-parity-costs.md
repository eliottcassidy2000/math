# One-bit routing on the width-84 audit depends on which tests are charged

Apply the [exact ordered row/parity cost recurrence](https://github.com/eliottcassidy2000/math/blob/69edf87a5c48bd2c4757aa9dc9f89a0bb3db8100/research/collatz-width84-final-bank-ordered-row-and-parity-costs.md) separately on the groups specified by an already known label. Choose a single common 12-prime inventory from the thirteen optimal inventories; orders can vary by label. Allow the strong tables, as in the first row of the source note. Costs are arithmetic tests only; the branch and count were already recorded during generation.

| Routing label | Row-prime tests | Parity-prime tests |
|---|---:|---:|
| None | 5244 | 9191 |
| Branch only | 5190 | 9127 |
| Odd-count parity | 5197 | 9105 |
| Best count threshold (54 versus larger) | 5012 | 9090 |
| Full odd count | 4955 | 9000 |
| Branch and full odd count | 4866 | 8832 |

There is a better one-bit threshold for the scalar parity cost if it can refer to the branch: **is this branch 0 with exactly 54 odds?** That bit gives **9032**, while remaining worse than the pure count threshold for row cost (5071 versus 5012). In fact these two respective winners are optimal among all Boolean functions of the branch bit and the count-threshold bit. Both one-bit optima choose the common bank {5,11,17,19,31,73,97,127,193,409,577,769}. They do not rely on acquiring a new suffix bit or rereading a Pell phase.

Replay: read M,P,base from the [bank enumeration](https://github.com/eliottcassidy2000/math/blob/c1705281826c40fcac877da2a4020b7332a8a309/research/collatz-width84-two-prefixes-sharp-12-prime-final-bank-selective-ternary.md); read ord from the linked ordered-cost note. Append:

```js
function price(f,par){
 const G=new Map;
 for(const r of M){const x=f(r);if(!G.has(x))G.set(x,[]);G.get(x).push(r);}
 return Math.min(...base[0].banks.map(b=>
   [...G.values()].reduce((a,R)=>a+ord(b,b,par,R,P)[0],0)));
}
for(const par of [false,true]){
 const F=[r=>0,r=>r.i,r=>r.h%2,r=>+(r.h>54),r=>r.h,r=>2*r.h+r.i];
 const want=par?[9191,9127,9105,9090,9000,8832]:[5244,5190,5197,5012,4955,4866];
 if(String(F.map(f=>price(f,par)))!==String(want))throw Error("labels");
 const a=Array.from({length:8},(_,i)=>price(r=>i>>((r.i<<1)|+(r.h>54))&1,par));
 const b=Math.min(...a);
 if(b!==(par?9032:5012)||a.indexOf(b)!==(par?1:5))throw Error("Boolean labels");
 for(const t of [54,55,56,57])if(price(r=>+(r.h>t),par)<want[3])throw Error("threshold");
}
```

The two-prefix scope and the exact arithmetic vetoes are unchanged.