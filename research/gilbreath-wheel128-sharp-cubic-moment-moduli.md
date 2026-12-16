# The third gap moment needs modulus 305, or at most 169 after the first two reads

For the [14-swap exact wall-and-seam fiber](https://github.com/eliottcassidy2000/math/blob/72961010d0055cf52469acb25fa738f4bbec7f66/research/littlewood-gilbreath-wheel128-exact-wall-alias-and-third-moment.md), the first two exact raw gap moments still collide and the third resolves the cube. The third need not be read exactly. Here are sharp finite moduli, assuming the first two moments have already been read exactly:

| Third read | Fixed least modulus | Worst least modulus chosen after the first two |
|---|---:|---:|
| Raw cubic gap moment | **305** | **169** |
| Normalized square sum of swap addresses | **305** | **137** |
| Either read, constrained to a prime modulus when needed | **317** | **193** |

The fixed modulus 305 is coprime to 72, so it works for both reads. Their adaptive budgets differ because choosing a modulus that shares factors with 72 can discard digits of the raw moment. If the raw reading must be a power of two, the precise cutoff is **2^14** (normalized square sum: 2^11).

## Proof and exact relation between the reads

Each hidden swap at index i replaces (6,30) by (30,6). The degree-d raw gap moment changes by 24[i^d−(i+1)^d]. For a subset A of swaps, write c=|A|, s=Σi and u=Σi². The first two raw moment differences from the reference are −24c and −24(2s+c), so they fix (c,s) exactly. The third difference is −24(3u+3s+c). Within a known fiber, the ambiguity is therefore in u, and a raw modulus m identifies exactly what u modulo m/gcd(m,72) identifies.

The 16,384 subsets form 2,650 fibers of (c,s), the largest with 30 elements. Among the 87,096 pairs within fibers the square-sum differences have 974 distinct positive values. A fixed modulus fails exactly when it divides one of these differences (after dividing the raw modulus by its gcd with 72 if the observer is raw). For adaptive moduli, use the differences from the specific first-two-moment fiber instead. The worst normalized adaptive case can be taken at (7,485); the worst raw and prime cases both occur at (7,473).

The largest square-sum difference within a fiber is 9,452. Consequently **every** normalized modulus ≥9,453 works; 9,452 itself fails. The first admissible moduli 305 and 317 are well below this monotone range. In the dyadic case the values 62,661 and 69,829 in one fiber differ by 7,168, so modulo 1,024 fails; modulo 2,048 separates all fibers. The factor 72 shifts the raw dyadic cutoff by three bits.

## Replay
```js
const J=[15,29,34,47,49,64,66,84,91,96,101,110,117,122], F=new Map();
for(let m=0;m<1<<J.length;m++){
 let c=0,s=0,u=0;for(let j=0;j<J.length;j++)if(m>>j&1){c++;s+=J[j];u+=J[j]**2;}
 const k=c+":"+s,a=F.get(k)??[];a.push(u);F.set(k,a);
}
const D=new Set();let pairs=0,maxFiber=0;
for(const a of F.values()){
 maxFiber=Math.max(maxFiber,a.length);
 for(let j=0;j<a.length;j++)for(let i=0;i<j;i++){D.add(Math.abs(a[j]-a[i]));pairs++;}
}
if(F.size!==2650||maxFiber!==30||pairs!==87096||D.has(0)||D.size!==974||Math.max(...D)!==9452)throw Error("fibers");
const prime=p=>{if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;};
const least=(a,k,filter=()=>true)=>{for(let q=1;;q++)if(filter(q)&&new Set(a.map(x=>k*x%q)).size===a.length)return q;};
const global=(k,filter=()=>true)=>{for(let q=1;;q++)if(filter(q)&&[...D].every(d=>k*d%q!==0))return q;};
const pow=q=>(q&(q-1))===0;
const f=[global(1),global(72),global(72,prime),global(1,pow),global(72,pow)];
const g=[1,72].map(k=>Math.max(...Array.from(F.values(),a=>least(a,k))));
g.push(Math.max(...Array.from(F.values(),a=>least(a,72,prime))));
if(f.join()!=="305,305,317,2048,16384"||g.join()!=="137,169,193")throw Error([f,g]);
```

These are exact checksum budgets on one finite synthetic wheel fiber. They do not distinguish arbitrary long moment aliases, and they are not primes or signs at the leading wall.
