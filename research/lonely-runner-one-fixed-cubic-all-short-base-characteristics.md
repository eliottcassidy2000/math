# One fixed cubic works across every characteristic with base clock at most 32

Use [Hadamard’s exhaustive base singleton-loss census](https://github.com/eliottcassidy2000/math/blob/6adb033ac2e7caac0ca3381b9d755ece2b89af18/research/lonely-runner-exact-base-spectrum-loss-through-clock32.md) and the [two-way exact strided transfer](https://github.com/eliottcassidy2000/math/blob/3a25cbbc2a696a04b67c67f4e2fd8eae85a392d1/research/lonely-runner-strided-fixed-bank-exact-transfer.md). The singleton plus the **same normalized pair (2,5)** works for **every odd characteristic whose stable base clock has at most 32 phases**, at every dyadic clock size. Normalize the offsets by the ratio of actual clock size to stable base size, for clocks at least the base size. Below the base size the singleton always works: for p=17 the lower coefficient lengths have odd norm bound at most 2, and for the other exceptional primes p≥97 the lower lengths have bound at most 32. Loss-free bases give loss-free smaller clocks by lane copying.

Exactly **eight** normalized cubic classes work simultaneously across the 29 bad base-32 characteristics: (1,7), (2,5), (2,6), (2,8), (3,5), (4,6), (6,7), (6,8), writing the fixed first offset as zero and quotienting by physical translations only. The eight are exactly the ones surviving p=97: the other 28 primes add *no* new exclusions to its eight. At p=17 all seven base-16 classes work; only the two listed pairs involving offset eight degenerate modulo eight. The other six give universal pairs with this cross-base convention, including (2,5). No singleton-only universal bank exists, already because of p=17.

Replay enumerates all 29,696 bad (mask,primitive target,characteristic) triples across base 32, with all 35 physical cubic classes. It reduces to the short base by exact transfer, not a cutoff in the long-clock size or in the prime. This does not yet control larger stable bases or prove the continuous runner inequality.

The [Hadamard census](https://github.com/eliottcassidy2000/math/blob/6adb033ac2e7caac0ca3381b9d755ece2b89af18/research/lonely-runner-exact-base-spectrum-loss-through-clock32.md) gives the complete prime list. The independent replay below computes values of every mask at every primitive base root by an exact subset recurrence, then tests the cubic only on the singleton failures. For p=17 check all base-16 classes using the preceding transfer note. The stride parameter still depends on p and the long clock; the normalized pair does not.

```js
function exact(p,B){
const m=(x)=>(x%p+p)%p; let d=2;const sq=new Set(Array.from({length:p},(_,i)=>m(i*i)));while(sq.has(d))d++;
const mul=([a,b],[c,e])=>[m(a*c+b*e*d),m(a*e+b*c)],pow=(x,n)=>{let y=[1,0];for(;n;n>>=1,x=mul(x,x))if(n&1)y=mul(y,x);return y};
let z;for(let i=1;i<p*p&&!z;i++){let w=[i%p,Math.floor(i/p)];if(pow(w,B)[0]===p-1&&pow(w,B)[1]===0)z=w}if(!z)throw p;
let roots=Array.from({length:B},(_,i)=>Array.from({length:B},(_,k)=>pow(z,(2*i+1)*k)));
const value=(b,R)=>{let a=0,c=0;for(let k=0;k<B;k++){let s=(b>>k&1)?1:-1; a+=s*R[k][0];c+=s*R[k][1]}return !!(a%p||c%p)};
const bad=[],A=new Int32Array(1<<B),C=new Int32Array(1<<B);
for(let i=0;i<B;i++){let R=roots[i],a=0,c=0;for(let j=0;j<B;j++){a+=R[j][0];c+=R[j][1]}
for(let b=0;b<(1<<B);b++){if(b){let u=b&-b,j=31-Math.clz32(u);A[b]=A[b^u]+R[j][0];C[b]=C[b^u]+R[j][1]}
if((2*A[b]-a)%p===0&&(2*C[b]-c)%p===0)bad.push([b,i]);}}
const pairs=[],id=(t)=>{let x=0;for(let q of t)x|=1<<q;return x;};
for(let u=1;u<B;u++)for(let v=u+1;v<B;v++){let T=[0,u,v],w=id(T);if(T.some(i=>id(T.map(t=>(t-i+B)%B))<w))continue;pairs.push([u,v]);}
const rot=(b,u)=>((b>>u)|(~b<<(B-u)))&((1<<B)-1);
const misses=pairs.map(([u,v])=>bad.filter(([b,i])=>!value(b^rot(b,u)^rot(b,v),roots[i])).length);
return {p,B,z,bad:bad.length,never: pairs.filter((_,i)=>misses[i]===0),min:Math.min(...misses),pairs,misses};
}
const ps=[97,353,673,929,1249,1697,2017,2081,2273,2593,2657,3041,3361,4129,5153,5281,6113,7393,8609,8737,10273,11681,13217,16417,16673,16993,17569,17761,49121];
const rows=ps.map(p=>exact(p,16));
const good=rows[0].pairs.filter((_,i)=>rows.every(u=>u.misses[i]===0));
if(JSON.stringify(good)!=="[[1,7],[2,5],[2,6],[2,8],[3,5],[4,6],[6,7],[6,8]]")throw Error(JSON.stringify(good));
if(rows.reduce((s,u)=>s+u.bad,0)!==29696)throw Error("count");
console.log(good);
```
