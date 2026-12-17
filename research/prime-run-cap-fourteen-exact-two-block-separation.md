# Exact separation of two maximum cap-14 prime runs

The smallest separator between **two admissible 253-point blocks with all internal gaps at most 14** is

    G = 1089641354074891458532678102420100564816250.

Thus two actual 253-prime cap-14 blocks cannot be consecutive across a gap smaller than G, at any starting height. Under Dickson, G is attained by actual consecutive blocks. Unconditionally, the computation does not show that either maximum block occurs.

## Local-to-global obstruction

The [cap-14 census](https://github.com/eliottcassidy2000/math/blob/07e060470dcbb351308db82dcadd9b66d56e64ba/research/prime-run-gap-fourteen-admissible-ceiling-253.md) gives the global ceiling 253 and 66 normalized admissible maximizers. A direct sieve checks that every cap-14 block starting at a prime at most 506 has at most 99 primes. Thus any proposed 506-prime join starts above 506, and its union of offsets must be admissible: otherwise some prime at most 506 would divide one of those strictly larger primes.

Write S,T for the two normalized blocks, d=max(S), and t=d+gap for the shift of T. For each prime q at most 506 let M_q(B) denote the classes missed by B. The union S ∪ (t+T) misses a class modulo q exactly if

    t mod q ∈ M_q(S) − M_q(T).

This reuses the [automatic composite guards](https://github.com/eliottcassidy2000/math/blob/ce9bb71bc66c75b5e8ab8c173350a9120d895713/research/prime-run-extremal-admissibility-automatic-interior-guards.md) in reverse: each block can omit a class alone, but for the join those classes have to agree after translation. Singleton pairs alone give the lower bound 133028386001778074936278631056666, which is not sharp. Tests at the remaining primes give G. The minimizing blocks in the replay have diameters 1790 and 1800; the second starts at shift G+1790. This is the exact *first admissible join*, not just the first hit in a sample. The search starts with upper endpoint 10^43; after finding any admissible join it only prunes shifts that could not improve the current minimum. A second direct residue-count check verifies the final witness at every relevant prime. Auxiliary CRT guards on all unnamed interior offsets preserve admissibility and, **conditional on Dickson**, turn this witness into genuinely consecutive primes, including across the separator.

## Consequences for Gilbreath source cones

With b gaps above 14, split the run into b+1 capped blocks. If each separator is smaller than G, no neighboring blocks can both have 253 points. Pair disjoint successive blocks to obtain

    number of primes ≤ 253(b+1) − floor((b+1)/2).

In particular, 506 consecutive primes spanning less than G contain at least two gaps greater than 14, not just one. A depth-504 cone in the ordinary prime-gap row reads 506 primes and inherits this bound on its inputs. It does not say that either forced large gap contributes uncanceled to the apex. If only s of the b separators are smaller than G, one can still subtract the size of a maximum matching on the path of blocks using those s edges: each matched edge costs at least one point, with no double counting. This transfers partial separator information without bounding the total span.

## Exact replay (JavaScript, Node.js)

The census uses the [Erdős covering wheel recursion](https://github.com/eliottcassidy2000/math/blob/295936309c87ca15e80d1a4039af6e7c6bfff8dd/research/prime-run-caps-erdos-covering-and-gilbreath-cones.md) with a fixed target count of 253. All shifts, modulus products and endpoints use BigInt; machine-number arithmetic is confined to small residues, wheel indices and scores. For a singleton pair the allowed congruence is forced; the other ten explicitly merged prime constraints are just a search accelerator. Every remaining prime is checked at every tested candidate below the incumbent.

```js
const P=Array.from({length:1200},(_,i)=>i).filter(p=>{if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true});
function atlas(z){
 const base=P.filter(p=>p<=z), M=base.reduce((a,p)=>a*p,1), f=new Uint8Array(M);
 for(const p of base)for(let j=0;j<M;j+=p)f[j]=1;
 let a=[];for(let i=1;i<M;i++)if(!f[i])a.push(i);
 const s=a.findIndex((x,i)=>(a[i+1]??(a[0]+M))-x>14);
 a=a.slice(s+1).concat(a.slice(0,s+1).map(x=>x+M));const out=new Map();
 function split(a,i){let x=0;for(let y=1;y<=a.length;y++)if(y===a.length||a[y]-a[y-1]>14){if(y-x>=253)visit(a.slice(x,y),i);x=y;}}
 function visit(a,i){for(;P[i]<=a.length;i++){const p=P[i], c=new Uint16Array(p);for(const x of a)c[x%p]++;
 if(c.includes(0))continue;
 for(let r=0;r<p;r++)if(a.length-c[r]>=253)split(a.filter(x=>x%p!==r),i+1);
 return;}
 if(a.length!==253)throw Error("maximum exceeded");a=a.map(x=>x-a[0]);out.set(a.join(","),a);}
 split(a,base.length);return [...out.values()].sort((a,b)=>a.join(",").localeCompare(b.join(",")));
}
function verify(T,B,levels){
 const Q=P.filter(p=>p<=506);
 const masks=T.map(a=>Q.map(p=>{const seen=new Uint8Array(p).fill(1);for(const x of a)seen[x%p]=0;return {seen,u:Array.from(seen.keys()).filter(i=>seen[i])};}));
 const I=Q.map(p=>Array.from({length:p},(_,r)=>{for(let j=1;j<p;j++)if(r*j%p===1)return j;return 0;}));
 let checks=0, nodes=0, floor=null,best=null,hit=null;
 const mod=(x,q)=>(x%q+q)%q;
 for(let i=0;i<T.length;i++)for(let j=0;j<T.length;j++){
 const d=BigInt(T[i].at(-1)), lo=d+15n; let hi=d+(best??B);
 const A=masks[i], C=masks[j], rest=[];
 function lift(a,m,k,v){const q=Q[k],p=BigInt(q);return a+m*BigInt(mod((v-Number(a%p))*I[k][Number(m%p)],q));}
 let a=0n,m=1n;
 for(let k=0;k<Q.length;k++){
 const u=A[k].u,v=C[k].u,q=Q[k];if(u.length+v.length>q)continue;
 if(u.length===1&&v.length===1){a=lift(a,m,k,mod(u[0]-v[0],q));m*=BigInt(q);}
 else rest.push(k);
 }
 function first(a,m){return a<lo?a+(lo-a+m-1n)/m*m:a;}
 const f=first(a,m)-d;if(floor===null||f<floor)floor=f;if(f>=B)continue;
 rest.sort((i,j)=>A[i].u.length*C[i].u.length*Q[j]-A[j].u.length*C[j].u.length*Q[i] || i-j);
 const filters=rest.slice(0,levels).map(k=>{const q=Q[k], seen=new Uint8Array(q);for(const x of A[k].u)for(const y of C[k].u)seen[mod(x-y,q)]=1;return Array.from(seen.keys()).filter(i=>seen[i]);});
 function valid(t,k){const q=Q[k], r=Number(t%BigInt(q));for(const x of A[k].u)if(C[k].seen[mod(x-r,q)])return true;return false;}
 function scan(a,m,h){
 let t=first(a,m);if(t>=hi)return;
 nodes++;
 if(h===filters.length||m>=B){for(;t<hi;t+=m){checks++;let good=true;
  for(let l=h;l<rest.length;l++)if(!valid(t,rest[l])){good=false;break;}
  if(good){best=t-d; hi=t;hit={i,j,gap:best.toString(),shift:t.toString()};}
 }return;}
 const k=rest[h];for(const r of filters[h])scan(lift(a,m,k,r),m*BigInt(Q[k]),h+1);
 }
 scan(a,m,0);
 }
 return {nodes,checks,singleton:floor.toString(),hit};
}
const A=atlas(13), B=atlas(17);
const check=(ok)=>{if(!ok)throw Error("check failed");};
check(A.length===66 && JSON.stringify(A)===JSON.stringify(B));
check(new Set(A.map(a=>a.at(-1))).size===2 && A.every(a=>[1790,1800].includes(a.at(-1))));
let early=0;
for(let i=0;P[i]<=506;i++){
  let j=i+1;
  while(j<P.length && P[j]-P[j-1]<=14)j++;
  check(j<P.length);
  early=Math.max(early,j-i);
}
check(early===99);
const r=verify(A,10n**43n,10);
check(r.hit.gap==="1089641354074891458532678102420100564816250");
const left=A[r.hit.i],right=A[r.hit.j],t=BigInt(r.hit.shift);
for(const q of P.filter(q=>q<=506)){
  const u=new Set(left.map(x=>x%q)),v=Number(t%BigInt(q));
  for(const x of right)u.add((x+v)%q);
  check(u.size<q);
}
console.log(r,left.at(-1),right.at(-1));
// Optional independent fixed-bound enumerations:
check(verify(A,10n**37n,0).hit===null);
check(verify(A,10n**41n,7).hit===null);
```
