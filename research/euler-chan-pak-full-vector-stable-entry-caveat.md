# The half-length transient bound cannot hold on arbitrary argument vectors

The [dyadic cover clock](https://github.com/eliottcassidy2000/math/blob/a07119824236cf43f6d8c05876454fbe1a311c2d/research/euler-chan-pak-dyadic-clock-linear-entry.md) uses Bf(k)=k²f(k)+k(f(k+1)−f(k−1)). An improved entry estimate may exploit the special submodule of odd integral polynomial functions. But on the **full** module of functions modulo 2^s, ceil(s/2) steps are insufficient, already for s=4.

Work modulo 16 and start with f the indicator of argument 2. Put z=f−B^16 f. Direct replay gives B² z≠0 and B³ z=0. Thus z is a vector in the nilpotent part surviving more than two steps. Also B²f cannot be in the stable image: if it were, then B²z=(I−B^16)B²f would be in the stable image, but it is a nonzero vector killed by B. The stable image and eventual kernel have trivial intersection.

```js
const B=f=>f.map((x,k)=>(k*k*x+k*(f[(k+1)&15]-f[(k-1)&15]))&15);
const f=Array.from({length:16},(_,k)=>+(k===2));
let v=f;for(let j=0;j<16;j++)v=B(v);
const z=f.map((x,k)=>(x-v[k])&15), zz=B(B(z));
if(zz.join()!=="0,8,8,8,0,8,8,8,0,0,0,0,0,0,0,0"||B(zz).some(Boolean))throw Error("transient");
```

The pitfall in the unrestricted claim is that odd argument values being even does not imply they are all equal modulo four. Their differences can still be 2 modulo four, so multiplying by an even argument does not always gain two bits at each iteration. This counterexample is not an odd integral polynomial function and does not disprove a sharper bound restricted to that invariant submodule or to the two starting clocks.
