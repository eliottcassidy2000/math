# Wheel through 23: exact minimum slope by phase pruning

The [one-orbit atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/062119a22e8614f7372c4722d2af068bfb5fddfb/abstract-concepts/monotone-wheel-lift-one-orbit-all-phases.md) reduces each phase to a single greedy cycle. The [19-wheel result](https://github.com/eliottcassidy2000/math/blob/2224a3af2b03fc106e9e30f92e41e96b8df347b2/research/gilbreath-terminal-band-nineteen-wheel-exact-rotation-slope.md) computes all its parent phases. This note adds a second pruning: a bigger wheel cannot give a smaller minimum endpoint *from any common admissible start*, since every walk on the bigger wheel is legal on the smaller one. Hence the phase's asymptotic quotient mean cannot decrease.

**Result.** For half-gaps 1+2^k t on the wheel through 23, the least quotient slope is 75016/48821, uniquely at k=2526 modulo 3960. Thus any such band of L consecutive prime gaps, with all primes above 23, satisfies
```
sum t >= (75016/48821)*L - 111546435 .
```
The slope 1.53655... improves 1.36788... on the 19-wheel. The additive constant is the wheel-size bound, not claimed optimal. A greedy walk at the minimizing phase has a cycle of length 48,821 and quotient sum 75,016, and shows the slope is best for the wheel alone. This neither proves attainment by primes nor forces a mixed-parity wall to supply such a band.

## Certificate

The parent wheel W=4,849,845 has period 360. Adding 23, where 2 has order 11, yields period 3960 and wheel size 111,546,435. A first calculation on the 11 lifts of k=6 found the candidate 75016/48821. The only parent phases with 19-wheel mean at most that candidate are
```
6 126 246 186 306 78 258 150 198 42 270 318 45 66 46 222
```
as checked by the 19-wheel replay comparing integer products. No lift of any other parent can improve or tie the candidate. On the 176 refined phases, the leading (phase, quotient sum, cycle length) are
```
2526   75016     48821
2166  225053    146143
1206  209260    135875
2886   75024     48309
6    1725583   1109123
```
The bounds are exact comparisons of integer products. The phase scan uses Floyd's algorithm from 1, with no table of visited residues. This keeps memory at one byte per wheel residue for the unit sieve; the orbit step itself uses constant memory. The following checker reproduces the minima and can also check the 16-parent filter using the parent wheel.

```js
function make(pr) {
  const W=pr.reduce((x,p)=>x*p,1), unit=new Uint8Array(W).fill(1);
  for(const p of pr)for(let j=0;j<W;j+=p)unit[j]=0;
  return {W,unit};
}
function phase({W,unit},k) {
  let M=1;
  for(let i=0;i<k;i++)M=2*M%W;
  const d=2*M%W;
  function succ(x) {
    x+=2; if(x>=W)x-=W;
    while(!unit[x]){x+=d;if(x>=W)x-=W;}
    return x;
  }
  let x=succ(1),y=succ(x);
  while(x!==y){x=succ(x);y=succ(succ(y));}
  const start=x;
  let len=0,sum=0;
  do{
    x+=2; if(x>=W)x-=W;
    while(!unit[x]){x+=d;if(x>=W)x-=W;sum++;}
    len++;
  }while(x!==start);
  return [k,sum,len];
}
const ps=[3,5,7,11,13,17,19];
const parent=make(ps);
const keep=[];
for(let k=0;k<360;k++){
  const r=phase(parent,k);
  if(r[1]*48821<=75016*r[2])keep.push(k);
}
if(keep.length!==16)throw Error('filter');
const wheel=make([...ps,23]),out=[];
for(const k of keep)for(let i=0;i<11;i++)out.push(phase(wheel,k+360*i));
out.sort((a,b)=>a[1]*b[2]-b[1]*a[2]||a[0]-b[0]);
if(out.length!==176||out[0].join(',')!=='2526,75016,48821'||
   out[0][1]*out[1][2]>=out[1][1]*out[0][2])throw Error('minimum');
```

The additive guarantee follows exactly as for 19: all starts can be lifted to one class modulo 2M within a period, and the gap between same-class ordered greedy paths remains less than 2MW. Averaging along the minimizing cycle for that phase bounds the quotient loss from any start by at most W. The pruning rule only concerns slopes; it does not justify pruning worst transient losses at an intercept sharper than this bound.
