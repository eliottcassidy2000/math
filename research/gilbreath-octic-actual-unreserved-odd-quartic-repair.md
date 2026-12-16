# An unreserved odd quartic move on the prescribed octic chart

On the exact published width-1,048,576 board for shape (32,192), stop immediately before the grade-four repair. The odd residual is −36,552,634,592,168,741. The [sixteen-flip unit](https://github.com/eliottcassidy2000/math/blob/e2fca3211d07fff82c230e2f66031e4768c182cb/research/gilbreath-odd-quartic-unit-exact-sixteen-flips.md) has a legal *unreserved* positive translate at center 91,241 and odd dilation 97. The sixteen sites are neither holes nor reserved positions. This leaves an even residual, −36,552,634,680,698,022. Re-running the existing higher-digit repair certifies the full octic witness with 40,926 reversals, unchanged, and 1,736 total repair toggles rather than the original 1,570. Thus it provides an unreserved parity correction, not a reduction in total toggles or a complete replacement of the reserved bank.

Among the odd dilations 1,3,…,129, this is the only entirely unreserved oriented copy of this stencil on the (32,192) board. On the (16,320) board the same stencil hits 808 positive and 742 negative unreserved placements, all at scale 91. Here a positive move adds the even radii, drops the odd ones. The exact increase on (32,192) is 97⁴ = 88,529,281. Both figures are only for this stencil and the published pre-grade-four masks.

## Deterministic replay

Use the [original calculation](https://github.com/eliottcassidy2000/math/blob/f8736bc27803322ec083e7a79225940966aab380/research/gilbreath-four-hole-octic-exact-onset-1048576.md). Insert the following at the top of its loop `for(let k=1;k<=4;k++)` in `close`, before reading the residual `q`. Update the final expected count for `result[1].repairs` to 1736. The original final direct check, not merely the moment decoder, still runs.

```js
if(k===4&&which===1){
 const t=91241,d=97;
 const add=[36,54,72,76].flatMap(v=>[t-v*d,t+v*d]);
 const drop=[35,59,65,79].flatMap(v=>[t-v*d,t+v*d]);
 if(add.concat(drop).some(j=>reserved.has(j)||hole.has(j)))throw Error("not free");
 const old=rem.slice();
 for(const j of add)put(j,1);
 for(const j of drop)put(j,-1);
 if(rem.slice(0,4).some((v,j)=>v!==old[j])||old[4]-rem[4]!==97n**4n)throw Error("odd lever");
 repairs+=16;
}
```

For the full bounded atlas, before inserting the change, try all odd d≤129 and all t with 79d≤t<131072−79d. In each orientation require every dropped site in selected, every added site outside selected, and every named site outside reserved (which already includes holes).

Connected to the [eight-slot incompatibility test](https://github.com/eliottcassidy2000/math/blob/1c34e51b183add35523fa949cf9839678867909d/research/gilbreath-two-eight-slot-quartic-spectrum-parity-and-chart.md): the wider stencil crosses the parity class on this actual frozen chart. It does not settle the decic onset or prove anything about occurrence in consecutive-prime gaps.
