# Fixed strided cubic banks transfer in both directions

Use the [short-lane repair theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/3ab41171aa8214743bd5207e5c86b1178ac7bee0/research/lonely-runner-all-dyadic-clocks-base-lane-cubic-repair.md), with half-length M=BH and the same irreducible fibers X^H−y. A fixed list of short cubics, together with the singleton, works for all length-B sign masks and all primitive targets **if and only if** the fixed list of their H-strided cubics works for all length-M sign masks and all primitive targets. In particular, the optimization of strided menus is exactly independent of the number of lanes, not just bounded independently of it.

Forward: a long singleton zero means every short singleton at y=ζ^H is zero. On any named lane the fixed short bank supplies a success. The same strided long cubic has that nonzero entry in its remainder modulo X^H−y and hence is nonzero at ζ.

Reverse: given a bad short mask, repeat it identically on every lane, meaning f_(r+Hj)=g_j for 0≤r<H. Any strided shifted product then also repeats its short row on every lane. Its long value at ζ is the short value at y times 1+ζ+⋯+ζ^(H−1). This factor is nonzero, since ζ^H=y≠1. Every bad short target lifts to primitive long targets, and all the named zeros survive.

## Examples valid at every larger dyadic length

- At p=7 and 23 the base has B=8. The odd norm bound is 32 and each vanished root would cost p² (the orbit length modulo 16 is two). Thus **the singleton alone is nonzero everywhere** on every dyadic clock. The cubic menu has size zero.
- At p=17 the base has B=8. There are 128 bad (mask, primitive target) pairs; each of the seven translation classes of genuine triples repairs all 128. The singleton plus *any* one strided cubic class is optimal on every full clock of length ≥16.
- At p=97 the base has B=16. There are 10,752 bad pairs. Exactly eight of the 35 strided single-cubic classes work, represented by offsets (1,7), (2,5), (2,6), (2,8), (3,5), (4,6), (6,7), (6,8) after the fixed zero offset. This holds at every full clock of length ≥32. A menu with one cubic is optimal even without the striding restriction, because the copied short mask rules out zero; the count of eight is only for the strided choices. The counts quotient only by physical translation, not by units, reversal, or sign switches.

This does not fix a menu across characteristics or solve the continuous runner problem. It complements the [universal integer verifier](https://github.com/eliottcassidy2000/abstract-structures/blob/db13195f8844b10779ef7e6cf242f77050486f1b/research/lonely-runner-marked-cubic-tensor-exact-integral-certificate.md) by giving an a priori restricted bank in one characteristic. The copied-lane reverse test echoes the [period-37 duplicate orbit budget](https://github.com/eliottcassidy2000/math/blob/eb9a07777485472b2672433070e1b1de1053e1f5/research/gilbreath-period37-hidden-frame-noisy-permuted-wires.md) and the [synthetic Gilbreath weighted fold](https://github.com/eliottcassidy2000/math/blob/4ff75e369d8111208db5fca19c8a3fe4f15b45f3/research/gilbreath-weighted-fold-tiles-after-zero-contraction.md), where repeating the same carrier does not supply another independent test.

## Exact replay

```js
function exact(p,B){
const m=(x)=>(x%p+p)%p; let d=2;const sq=new Set(Array.from({length:p},(_,i)=>m(i*i)));while(sq.has(d))d++;
const mul=([a,b],[c,e])=>[m(a*c+b*e*d),m(a*e+b*c)],pow=(x,n)=>{let y=[1,0];for(;n;n>>=1,x=mul(x,x))if(n&1)y=mul(y,x);return y};
let z;for(let i=1;i<p*p&&!z;i++){let w=[i%p,Math.floor(i/p)];if(pow(w,B)[0]===p-1&&pow(w,B)[1]===0)z=w}if(!z)throw p;
let roots=Array.from({length:B},(_,i)=>Array.from({length:B},(_,k)=>pow(z,(2*i+1)*k)));
const value=(b,R)=>{let a=0,c=0;for(let k=0;k<B;k++){let s=(b>>k&1)?1:-1; a+=s*R[k][0];c+=s*R[k][1]}return !!(a%p||c%p)};
const bad=[];for(let i=0;i<B;i++)for(let b=0;b<(1<<B);b++)if(!value(b,roots[i]))bad.push([b,i]);
const pairs=[],id=(t)=>{let x=0;for(let q of t)x|=1<<q;return x;};
for(let u=1;u<B;u++)for(let v=u+1;v<B;v++){let T=[0,u,v],w=id(T);if(T.some(i=>id(T.map(t=>(t-i+B)%B))<w))continue;pairs.push([u,v]);}
const rot=(b,u)=>((b>>u)|(~b<<(B-u)))&((1<<B)-1);
const misses=pairs.map(([u,v])=>bad.filter(([b,i])=>!value(b^rot(b,u)^rot(b,v),roots[i])).length);
return {p,B,z,bad:bad.length,never: pairs.filter((_,i)=>misses[i]===0),min:Math.min(...misses),pairs,misses};
}
const a=exact(17,8), b=exact(97,16);
if(a.bad!==128||a.never.length!==7||b.bad!==10752||b.never.length!==8)throw Error("count");
console.log(a,b);
```
