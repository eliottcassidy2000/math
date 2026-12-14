# Which recurrent driver words can a spatially periodic top row supply?

[Sharp finite physical embedding](https://github.com/eliottcassidy2000/math/commit/548bd2f8f69438c2a46eb047d400a0aab6ae2186) · [Gilbreath extreme-height ancestor test](https://github.com/eliottcassidy2000/math/commit/d5072aa2c1f2974c65b5a160aa416be0b171bfd7) · [Florian Breuer, Ducci sequences in higher dimensions](https://math.colgate.edu/~integers/h24/h24.pdf).

Any finite common driver prefix can be embedded in a sufficiently wide finite triangle. An infinite bounded spatially recurrent top row is different: eventually it supplies only 0 and one positive value. In the spatially periodic binary model one can then solve the inverse question exactly: given a periodic temporal driver word, find the least possible spatial period, or certify that none exists.

## The binary reduction and its scope

Let D be the absolute neighbor difference on a bi-infinite nonnegative integer row with finite alphabet. If M is its maximum, a height M at depth h forces all h+1 ancestors into {0,M}. One can see this by descending the cone one row at a time: an edge of difference M pins both endpoints at extremes, and each adjacent edge with difference either 0 or M propagates that restriction. Hence if the top row is uniformly recurrent and has even one intermediate value between 0 and M, the maximum M dies uniformly at some finite depth. Indeed such a value occurs in every sufficiently long interval. Uniform recurrence survives D, since any occurrence of a finite output word has a finite input word giving it, whose repeated occurrences give repeated output occurrences. Iterate the maximum drop until the row is zero or has alphabet contained in {0,b} for one b. This extends the elementary maximum argument beyond the periodic spatial setting.

For spatial period n and starting maximum M≥1, each strict drop costs at most n−1 rounds, so a scaled binary or zero row is reached by (M−1)(n−1). The classical cyclic Ducci result that the recurrent part is scaled binary is not new; the point here is the maximum-drop comparison with uniformly recurrent rows and the inverse temporal read below. In particular, repeating two *distinct positive* drivers can be a long finite common run, but cannot be a perpetual trace from a spatially periodic or uniformly recurrent bounded top row.

## Invert the binary time trace

Normalize b to 1. Write T for shift in time and S for shift in space. Then D=1+S over F₂. If y is the temporal read at spatial site 0, the entire space-time pattern is forced by
```
u_j = (1+T)^j y    (j≥0).
```
The exact local equation is T u_j = u_j+u_(j+1). A temporal word y of pure period, nonzero, therefore comes from a cyclic spatial row of length n **if and only if**
```
((1+T)^n−1)y=0.
```
Necessity is spatial closure; sufficiency constructs the displayed columns modulo n and directly verifies every update. This also proves that on a recurrent binary ring the temporal period at any one site equals the whole row's temporal period: the time word recovers every spatial column.

Let R(t) be the monic minimal polynomial annihilating the temporal word. If t+1 divides R, no finite spatial ring works, since (1+t)^n−1 is nonzero at t=1. Otherwise 1+t is a unit in F₂[t]/(R), and the least spatial period is exactly its multiplicative order there. More explicitly, for R=product f_i^(e_i) over distinct monic irreducibles, put d_i=ord_(F₂[t]/f_i)(1+t). Then the least period is
```
2^ceil(log₂(max_i e_i)) · lcm_i d_i .
```
Each d_i is odd. For odd k, a root of (1+t)^k−1 other than t=1 is simple by the derivative, and multiplying k by 2^a raises each multiplicity by exactly 2^a. This proves the formula including repeated temporal factors. The all-zero word is realized at spatial period one.

Equivalently the scaled-binary recurrent traces on a given n=2^nu m, m odd, are the words annihilated by ((1+t)^m−1)^(2^nu)/t^(2^nu). The omitted factor is the nilpotent time part, which cannot divide the annihilator of a purely periodic word. For example 011 has R=t²+t+1 and needs exactly spatial period 3, whereas 001 has R=t³+1 and cannot occur. No nonzero trace of pure 2-power time period occurs on any finite spatial ring because its R is a power of t+1.

A fixed spatial period for raw prime gaps is itself not a supply theorem. The result classifies a mathematical cyclic carrier and constrains any proposed periodic surrogate for a prime seam, not general prime-gap behavior.

Replay: exhaust all binary spatial rings through n=10 and 1,966 pure temporal words of periods at most 10; compare direct observation with the inverse spatial action on the temporal word.
```js
const rot=(x,n)=>(x>>>1)|((x&1)<<(n-1));
const step=(x,n)=>x^rot(x,n);
const minPeriod=(y,n)=>{let d=1;while(d<n){if(n%d===0&&Array.from({length:n},(_,i)=>y[i]===y[i%d]).every(Boolean))return d;d++;}return n;};
const cyclic=new Map;
let states=0,waves=0;
for(let n=1;n<=10;n++)for(let x=0;x<2**n;x++){
 let v=step(x,n),a=[x&1],seen=new Set([x]);
 while(!seen.has(v)){a.push(v&1);seen.add(v);v=step(v,n);}
 if(v!==x)continue;
 const p=minPeriod(a,a.length);if(p!==a.length)throw Error('trace loses period');
 if(p>10)continue;
 const key=a.join('');if(!cyclic.has(key))cyclic.set(key,n);states++;
}
for(let p=1;p<=10;p++)for(let y=0;y<2**p;y++){
 const L=Array.from({length:p},(_,i)=>y>>i&1);
 if(minPeriod(L,p)!==p)continue;
 let x=step(y,p),seen=new Set([y]),n=1;
 while(x!==y&&!seen.has(x)){seen.add(x);x=step(x,p);n++;}
 if(x!==y)n=Infinity;
 const direct=cyclic.get(L.join(''))??Infinity;
 if(Math.min(n,11)!==Math.min(direct,11))throw Error('inverse dimension');
 waves++;
}
console.log(states,waves);
```
