# Optimal 24-flag three-local cyclic banks at distances five through nine

The [24 named flags of the finite 6,553,903 Gilbreath certificate](https://github.com/eliottcassidy2000/math/blob/a52cad3bf788624c0edc6489e779e94a597efd61/research/gilbreath-five-bit-reverse-budgets-six-million-repair-jumps.md) give an odd set of valid repairs. No nonzero translation preserves that set, so each nonzero flag difference crosses the pass boundary somewhere. Full fixed XOR classification against w wrong replies and e erasures therefore needs minimum code distance d=2w+e+1. When each query touches at most three flags, the singleton incidence lower bound is 24d/3=8d.

The bound is attained without systematic direct reads at each of **distances 5,6,7,8,9**, using respectively **40,48,56,64,72** distinct queries. Two wrong replies plus an erasure cost 48 reads, versus [64 with systematic direct flags](https://github.com/eliottcassidy2000/math/blob/b08db1ca4e0914a4051365cc69871dad98558b9b/research/gilbreath-systematic-three-local-many-faults-transversal-triples.md). This complements the [distance-four bank](https://github.com/eliottcassidy2000/math/blob/b1b01478d5853161d6de6c904082558f65768973/research/weil-gilbreath-fourteen-toll-optimal-three-local-banks.md). It does not extend the prime endpoint.

## A nested cyclic core

In Z/24 write C_(a,b)(x)_i=x_i XOR x_(i−a) XOR x_(i−b). Use all C_(1,3) queries in every bank.

- At distance 5 add C_(1,11) at i≠0 mod 3.
- At distance 6 instead add all of C_(4,9).
- At distances 7,8,9 add to the distance-six core C_(1,2) at i=0 mod 3, i=0 or 1 mod 3, or every i, respectively.

Each added partial cycle meets the claimed degrees because the three offsets occupy distinct classes mod 3. Every input appears in exactly d checks in the distance-d bank. The first two full core transforms are invertible: their polynomials are units modulo X³−1, hence also modulo X²⁴−1=(X³−1)^8 over F₂. The code rechecks this by elimination.

For the distance-five bank any wrong word below target has first block weight at most four. Invert those 12,950 possible first blocks and check the sixteen extra queries. For the distance-six core and its extensions, any counterexample at distance at most nine must have core weight ≤8. At least one of the two full core blocks then weighs ≤4. Invert these short lists in both directions. The complete nonzero core spectrum through weight eight is **24 words of weight six and 18 of weight eight, with no words of weight seven or below six**. Evaluating the third stencil on these 42 words gives minima 7,8,9 for the extensions. The remaining words already weigh at least nine. Singletons attain every stated bound.

This combines the [period-versus-cokernel distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) (cyclic layout does not imply invertibility), [short incidence triples](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/README.md), and the [exact versus noisy readout](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md). The codes work on supplied toll flags; they do not infer those flags from raw primes.

## Replay

```js
const n=24,M=(1<<n)-1;
const rot=(x,k)=>((x<<k)|(x>>>(n-k)))&M;
const map=(x,a,b)=>x^rot(x,a)^rot(x,b);
function inverse(a,b){
 const B=Array(n).fill(0),R=B.slice();
 for(let i=0;i<n;i++){
  let x=map(1<<i,a,b), y=1<<i;
  for(let j=n-1;j>=0;j--)if(x>>j&1){
   if(B[j]){x^=B[j];y^=R[j];}else{B[j]=x;R[j]=y;break;}
  }if(!x)return null;
 }
 return z=>{let y=0;for(let j=n-1;j>=0;j--)if(z>>j&1){z^=B[j];y^=R[j];}return y;};
}
function pop(x){let w=0;for(;x;x&=x-1)w++;return w;}
function short(k,fn){
 let count=0;
 function f(i,t,v){
  if(t){count++;if(fn(v,t)===false)throw Error([v,t]);}
  if(t<k)for(;i<n;i++)f(i+1,t+1,v|(1<<i));
 }
 f(0,0,0);return count;
}

const core=[[1,3],[4,9]], fs=core.map(([a,b])=>inverse(a,b));
if(fs.some(x=>!x))throw Error("nonunit core");
const low=new Map();
for(const f of fs)short(4,(y,k)=>{const x=f(y),w=core.reduce((s,[a,b])=>s+pop(map(x,a,b)),0);if(w<=8)low.set(x,w);});
const hist=Array.from({length:9},(_,i)=>[...low.values()].filter(w=>w===i).length);
if(String(hist)!=="0,0,0,0,0,0,24,0,18")throw Error(String(hist));
const S=[0,0x249249,0x6db6db,M];
const minima=S.map(m=>Math.min(9,...[...low].map(([x,w])=>w+pop(map(x,1,2)&m))));
if(String(minima)!=="6,7,8,9")throw Error(String(minima));
const kept=M^0x249249;
const cnt=short(4,(y,k)=>k+pop(map(fs[0](y),1,11)&kept)>=5);
if(cnt!==12950)throw Error(String(cnt));
function masks(a,b,S){return Array.from({length:n},(_,j)=>j).filter(j=>S>>j&1).map(j=>
 (1<<j)^(1<<((j-a+n)%n))^(1<<((j-b+n)%n)));}
function degrees(B,d){if(new Set(B).size!==B.length||B.length!==8*d||B.some(x=>pop(x)!==3))throw Error('check count');
 for(let j=0;j<n;j++)if(B.filter(x=>x>>j&1).length!==d)throw Error([d,j]);}
degrees([...masks(1,3,M),...masks(1,11,kept)],5);
for(let k=0;k<4;k++)degrees([...masks(1,3,M),...masks(4,9,M),...masks(1,2,S[k])],6+k);
console.log({hist,minima,cnt});
```
