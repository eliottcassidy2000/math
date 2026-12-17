# Five fixed consecutive eta gaps fail with one arbitrary error

The [alternating-alias reduction](https://github.com/eliottcassidy2000/math/blob/515741d6160f373b466c33f6fdc0aa05ae45fd94/research/gilbreath-eta-first-row-one-erasure-one-lie-and-alternating-alias.md) and the [exact exclusion through 999,999,000](https://github.com/eliottcassidy2000/math/blob/f42afc925fbcec0e92afd2b6373ead04c2c977ff/research/ramanujan-gilbreath-alternating-gap-unitary-cube.md) left the 64-bit five-read question open. Here are two actual consecutive blocks, found with a CRT screen and verified completely by independent trial division:

```
159950251003,159950251031,159950251033,159950251037,159950251039,159950251051
319900502027,319900502041,319900502069,319900502071,319900502087,319900502093
```

Their eta-square first rows are
```
373217252373,  26658375172, 53316750345,  26658375173, 159950251045
373217252373, 746434504795, 53316750345, 426534002772, 159950251045
```
They agree exactly at positions 1,3,5. The common damaged transcript taking positions 1,2,3,5 from the second row and position 4 from the first is one change away from each. Thus five consecutive fixed reads fail. The [known six-read upper bound](https://github.com/eliottcassidy2000/math/blob/515741d6160f373b466c33f6fdc0aa05ae45fd94/research/gilbreath-eta-first-row-one-erasure-one-lie-and-alternating-alias.md) makes six **sharp** below 2^64 in the consecutive fixed-read model. The two changes have opposite directions under the two explanations, so this does not contradict the [known one-direction result](https://github.com/eliottcassidy2000/math/blob/2a1d55435f11c328b1333d2b0843a9acd3e90339/research/gilbreath-five-fixed-eta-reads-sharp-one-direction-errors.md). The [five-read adaptive guarantee](https://github.com/eliottcassidy2000/math/blob/912990e025994803417d08dccbaa46e000bc0064/research/heraclitus_gilbreath_eta_first_row_fault_budget.md) is also unaffected.

The search used the constant-ratio unitary chart, taking low offsets (0,28,30,34,36,48) at parameter y=159950251003 and high offsets (21,35,63,65,81,87) at parameter 2y. The three agreeing gaps are 28,4,12 on the lower block, half those lengths on the higher block, and each corresponding midpoint is doubled. Both required sites and *all* intervening odd addresses were tested. No assertion is made about the first possible start or the fixed prime-2 wall.

```js
const y=159950251003n;
const L=[[0n,28n,30n,34n,36n,48n].map(x=>y+x),
         [21n,35n,63n,65n,81n,87n].map(x=>2n*y+x)];
function prime(n){
 if(n===2)return true;if(n<2||n%2===0)return false;
 for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;
 return true;
}
for(const z of L){
 const a=[];for(let n=Number(z[0]);n<=Number(z.at(-1));n+=2)if(prime(n))a.push(n);
 if(a.join()!==z.join())throw Error('not consecutive');
}
const V=L.map(z=>z.slice(1).map((x,i)=>(x*x-z[i]*z[i])/24n));
if(V[0].join()!=='373217252373,26658375172,53316750345,26658375173,159950251045'||
   V[1].join()!=='373217252373,746434504795,53316750345,426534002772,159950251045')throw Error('readout');
```
