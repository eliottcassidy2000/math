# Linear-height signed ambiguity after 22 genuine initial primes

[Hadamard's positive-height calculation](https://github.com/eliottcassidy2000/math/blob/f9ae1c030283351a1b8728e6afd7af0bf0742997/research/gilbreath-positive-collar-exact-endpoint-height.md) shows that forcing every exterior comparison positive costs exponential height for fixed prefix. If mixed signs are allowed **but the complete sign sheet is still shared**, there is a linear-height countermodel to determination by signed parity.

Freeze the first 22 primes, through 79. Extend one top row by the arithmetic progression of gap 48 starting from 79, and the other by gap 50. For every width n≥33 with n≡1 or 2 modulo 32, the triangles have identical parity and complete comparison sheets (including equalities), yet the apex is 1 on the gap-48 rail and 3 on the gap-50 rail. The terminal top entries are 79+48(n−22) and 79+50(n−22). These are increasing odd synthetic tails, not consecutive primes. In particular a global polynomial height cap, by itself, does not eliminate signed ambiguity with an actual anchored prime prefix.

### Why the finite replay proves infinitely many widths

The first difference rows are the common prime-gap prefix followed by 48 or 50 forever. Their comparison signs agree: the transition from the last actual gap 6 is increasing in both cases, and subsequent comparisons are equalities. From depth two onward the row is supported in the first 21 slots; the full half-line evolves by applying x↦(|x_(i+1)−x_i|)_i with a zero after the end. A finite-width triangle is exactly the restriction to the legal triangular cells of the half-line triangle. The two depth-two words have common prefix
```
1,0,2,2,2,2,2,2,4,4,2,2,2,2,0,4,4,2,2,4
```
and their last entries are 42 and 44. The joint state has preperiod 13 and period 32. All comparison signs agree up to the first repeated pair, so they agree forever. At indices 30 and 31 of this joint orbit (depths 32 and 33), the first entries are (1,3). The full parity sheets agree because the two top parity sequences are identically 0,1,1,… and difference modulo two is XOR.

### Exact replay

```js
let l=[1,0,2,2,2,2,2,2,4,4,2,2,2,2,0,4,4,2,2,4,42];
let r=l.map((x,i)=>i===20?44:x);
const seen=new Map(), hits=[];
const diff=a=>a.map((x,i)=>(a[i+1]??0)-x);
for(let t=0;;t++){
  const key=l.join(",")+"|"+r.join(",");
  if(seen.has(key)){
    if(seen.get(key)!==13 || t!==45 ||
       hits.filter(j=>j>=13).join()!=="30,31") throw Error(key);
    break;
  }
  seen.set(key,t);
  if(l[0]===1&&r[0]===3)hits.push(t);
  const dl=diff(l), dr=diff(r);
  if(dl.some((x,i)=>Math.sign(x)!==Math.sign(dr[i])))throw Error(t);
  l=dl.map(Math.abs);r=dr.map(Math.abs);
}
```

This bridges the archived [staircase address and survival distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md), the [general signed-lift construction](https://github.com/eliottcassidy2000/math/blob/b241846a9f6e0f4fc9c5924f3a2a726a4e005017/research/gilbreath-full-signed-triangle-integral-lift.md), and the [local consecutive-prime alias](https://github.com/eliottcassidy2000/math/blob/88348fbd687c547b76cfe71632f4f9e8fd7eb5fc/research/littlewood-gilbreath-strict-signed-prime-window-two-hole-alias.md). It supplies small global height, an anchored prefix, and indefinitely matching comparisons, but not prime realization past that prefix.
