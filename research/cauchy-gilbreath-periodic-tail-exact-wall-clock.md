# An exact Gilbreath wall clock for periodic integer tails

Start the adjacent absolute-difference array with an odd positive wall entry followed by a periodic tail of nonnegative even integers. This is a synthetic model of an initial gap of 1 followed by even gaps; it is not a claim about consecutive primes. The cyclic bulk eventually reaches zero or an orbit with entries in {0,2c}. The new conclusion is an exact classification of the wall on that orbit:

* If the bulk reaches zero, the wall is thereafter constant at its value when this happens.
* If the eventual bulk orbit is nonzero with least temporal period L, let a be the odd wall value when the orbit starts. At the `floor(a/(2c))`-th nonzero forcing hit it enters (0,2c). This takes at most L times the ceiling of half that hit count. Thereafter it takes the two values r and 2c−r, where r is a modulo 2c.
* If r=c the two values coincide and the wall is constant at c. Otherwise the wall has least period exactly L, never 2L. A nonzero periodic bulk permits an eventually permanent leading 1 exactly when c=1.

## Why the clock cannot double

The cyclic bulk assertion is classical [Ducci dynamics](https://www.fq.math.ca/Papers1/49-1/CaragiuZaharescuZaki.pdf). It also follows directly: the maximum decreases weakly, so is constant at a value M on a recurrent orbit. To output M, both parents must be 0 or M. Conversely, to output either 0 or M from a parent already known to be 0 or M, the other parent must also be 0 or M. In particular, backward through one level of a *contiguous interval* whose values are all 0 or M and at least one is M, a single M first certifies both its parents and then adjoining relations propagate that certification along the whole interval. A maximal entry at depth at least p therefore forces its whole width-p cyclic ancestor row to be binary-valued at height M. Bounded integer states give recurrence; even inputs make M=2c.

Scale this final orbit by 2c and call its row e(t). Let S send e_i to e_(i+1) on the bulk ring, with the wall fed by e_0. The row evolves by D=I+S over F₂. For every t,

    XOR_{0≤i<t} e_0(i) = e_(−1)(t) XOR e_(−1)(0).

Indeed e_(−1)(i+1) XOR e_(−1)(i)=e_0(i). At t=L the right side is zero, so a cycle contains an even number of forcing hits; it contains at least one because an identically zero e_0 time trace would force every column to vanish by the same adjacent relation. This proves the deadline and that there is no extra wall flip at period L. Each hit subtracts 2c until the wall is inside (0,2c), then each hit flips r↔2c−r. If these values are distinct, the flip indicator recovers the forcing time trace, whose period equals L: by the adjacent relation the first column's period propagates to all bulk columns. Thus no shorter wall period is possible.

## Archive connection and obstruction

The [eventual recovery result](https://github.com/eliottcassidy2000/math/blob/3745a4f807bfd7901434f02cb23442be339b5d8d/research/gilbreath-eventual-recovery-after-finitely-many-large-gap-changes.md) separates bulk cooling from odd wall recovery. The present calculation does so for exactly periodic half-gaps, but after cooling there can remain a nonzero amplitude c>1, not just a bit. For example half-gaps (1,1,3) repeated, with odd wall starting at 1, eventually have bulk scale 4 and the wall is period three and visits both 1 and 3. So reducing the bulk to a binary stencil without preserving its scale is insufficient. The telescoping identity explains what the Rule 90 parity dictionary does retain: a neighboring bit stores cumulative wall flips.

## Replay

Checks the cyclic orbit and exact wall clock for 86040 instances, including all periods through length seven and bulk entries in {0,2,4,6}.

```js
const step=x=>x.map((v,i)=>Math.abs(v-x[(i+1)%x.length]));
let checks=0;
for(let p=1;p<=7;p++)for(let seed=0;seed<4**p;seed++){
 let x=Array.from({length:p},(_,i)=>2*((seed>>(2*i))&3));
 let seen=new Map,rows=[];
 while(!seen.has(x.join())){seen.set(x.join(),rows.length);rows.push(x);x=step(x);}
 const T=seen.get(x.join()),cyc=rows.slice(T),L=cyc.length,M=Math.max(...cyc[0]);
 if(cyc.some(y=>y.some(v=>v!==0&&v!==M)))throw Error("nonbinary cycle");
 if(!M)continue;
 const H=cyc.reduce((a,y)=>a+(y[0]===M),0);if(!H||H%2)throw Error("forcing parity");
 for(const start of [1,3,11,27]){
  const K=Math.floor(start/M), r=start%M;let h=0,a=start;
  for(let i=0;i<=L*(K+3);i++){
   let pred=h<K?start-M*h:(h-K)%2?M-r:r;
   if(a!==pred||(h>=K&&(h%2)!==((cyc[i%L].at(-1)===M)^(cyc[0].at(-1)===M))))throw Error([seed,i,a,pred]);
   const v=cyc[i%L][0];a=Math.abs(a-v);h+=+(v===M);
  }checks++;
 }
}
console.log(checks);
```
