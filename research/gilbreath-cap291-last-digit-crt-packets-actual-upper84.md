# Last-digit CRT packets and an actual cap-291 bound of 84

The previous [86-gap exclusion](https://github.com/eliottcassidy2000/math/blob/d0c2f44c02c2b6d65d4ace1d64c5cd0e2b33fc95/research/gilbreath-cap291-no-86-gap-prime-plateau-through-10e20.md) counted each bounded CRT representative and passed it one by one into the remaining tests. Here, most never need to be materialized after the last CRT digit. At length **85** the exhaustive [all-wheel word census](https://github.com/eliottcassidy2000/math/blob/cf0efc0b43d95fc8e8c164f6c3f8d1b3b03ab14b/research/gilbreath-cap291-all-wheel-96-and-finite-prime-exclusion.md) has 136 words at heights (15,159), 54 at (15,162), and none at other heights. The CRT sub-bank alone leaves **20,641,000** candidate starts above 1009 through 10^20; ten packet guards reduce this to **480** starts before the rest of the sieve. None survives primes through 1009. The consecutive-prime check below 1009 is empty. Thus actual high alternating plateaux with half-gap cap ≤291 have **at most 84 gaps** for starts through 10^20. No example attaining 84 is asserted.

## General exact compiler for a height-limited CRT sieve

Let r mod W be the common marked prefix of a candidate start. The final CRT prime q leaves a selected set of physical digits k∈[0,q) such that n=r+Wk passes q and the height range. For each guard prime p not yet in the CRT modulus, let S_p be its exact allowed start set. Precompute one bitset for each possible prefix residue t∈Z/p:
```
G[p,t] = { k in [0,q) : (t+(W mod p)·k) mod p belongs to S_p }.
```
At run time intersect the last-digit bitset with G[p,r mod p] for each batched guard. This is an exact joint filter on the same physical start, not a product of independent survival estimates. Only bits surviving the intersection need a scalar r+Wk and any leftover prime tests. Storage per p is p q bits (rounded to machine words); each prefix performs one wide modular reduction per tested p and ceil(q/w) machine-word intersections at word size w. This replaces up to q separate wide modular reductions per guard. At length 86 this reproduces the older 15,198,319 initial candidates, with just 298 remaining after the ten packet tests and zero at the end.

The [local-update/global-read atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md) separates physical reads from algebraic compression; here one prefix residue indexes an entire Boolean digit slab. The [guarded-computation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md) separates a junction guard from the final predicate; none of the bitset tests certifies primality. The [near-extremal cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/46766f30e2d8c112c3a80268b527d36b77b6b317/abstract-concepts/gilbreath-near-extremal-full-wheel-versus-actual-crt.md) preserves the same word across all sieve phases.

## Exact replay

Load wheel from the all-wheel census (the remaining four screened height pairs have no words at length ≥84). The banks count starts above Q only; small starts need the direct replay even if some endpoint is a sieve prime. Length-85 exclusion implies all longer actual words are excluded by taking the first 85 gaps (the high-plateau condition is preserved when truncating, since the cap can only go down).
```js
const bankSieve = function bankSieve(words,B,Q=1009){
 const ps=[];for(let p=2;p<=Q;p++)if(ps.every(q=>p%q))ps.push(p);
 let count=0,probes=0,surv=[],metrics=[];
 const pop=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
 for(const raw of words){
  const O=[0];for(const g of raw.split(",").map(Number))O.push(O.at(-1)+6*g);
  const rows=ps.map(p=>[p,Array.from({length:p},(_,r)=>r).filter(r=>O.every(x=>(r+x)%p))]);if(rows.some(([,S])=>!S.length))continue;
  const sorted=rows.slice().sort((a,b)=>a[1].length*b[0]-b[1].length*a[0]||a[0]-b[0]);
  let W=1n,chosen=new Set,st=[];
  for(const [p,S] of sorted){
   const q=BigInt(p),iv=Array.from({length:p},(_,i)=>i).find(i=>W*BigInt(i)%q===1n);chosen.add(p);
   st.push([q,W,Array.from({length:p},(_,r)=>S.map(t=>((t-r)*iv%p+p)%p).sort((a,b)=>a-b))]);W*=q;if(W>B)break;
  }
  const [q,w,table]=st.pop(),kmax=Number(q),C=Math.ceil(kmax/32);
  const guards=sorted.filter(([p])=>!chosen.has(p));
  const banks=guards.slice(0,10).map(([p,S])=>{
    const m=BigInt(p),d=Number(w%m),ok=new Uint8Array(p),bank=new Uint32Array(p*C);for(const s of S)ok[s]=1;
    for(let t=0;t<p;t++)for(let k=0;k<kmax;k++)if(ok[(t+d*k)%p])bank[t*C+(k>>>5)]|=1<<(k%32);
    return [m,bank];
  });
  const tail=guards.slice(10).map(([p,S])=>[BigInt(p),new Set(S)]);
  let local=0,tested=0;
  const M=new Uint32Array(C);
  function dfs(i,r){if(i===st.length){
   M.fill(0);const lo=r>BigInt(Q)?0:Number((BigInt(Q)-r)/w)+1,hi=Number((B-r)/w);
   for(const k of table[Number(r%q)]){if(k<lo)continue;if(k>hi)break;local++;M[k>>>5]|=1<<(k%32);}
   if(!M.some(Boolean))return;
   for(const [p,b] of banks){let B0=Number(r%p)*C,J=0;for(let j=0;j<C;j++){M[j]&=b[B0+j];J|=M[j];}if(!J)return;}
   for(let j=0;j<C;j++)for(let X=M[j];X;X&=X-1){
    const k=32*j+31-Math.clz32(X&-X),z=r+w*BigInt(k);tested++;
    if(tail.every(([p,S])=>S.has(Number(z%p))))surv.push({start:String(z),raw});
   }
   return;
  }
  const [p,step,T]=st[i];for(const k of T[Number(r%p)]){const z=r+step*BigInt(k);if(z>B)break;dfs(i+1,z);}
  }
  dfs(0,0n);count+=local;probes+=tested;metrics.push([local,tested]);
 }
 return {count,probes,surv,metrics};
};
const P=[5,7,11,13,17],E=[19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103];
for(const [N,A,B,C,D] of [[86,122,32,15198319,298],[85,136,54,20641000,480]]){
 const l=wheel(48,5,96,P,E,N,N).stats?.words??[],r=wheel(49,5,97,P,E,N,N).stats?.words??[];
 const z=bankSieve([...l,...r],10n**20n,1009);
 if(l.length!==A||r.length!==B||z.count!==C||z.probes!==D||z.surv.length)throw Error('85 frontier '+N);
}
const flag=new Uint8Array(60000);
for(let p=2;p*p<flag.length;p++)if(!flag[p])for(let k=p*p;k<flag.length;k+=p)flag[k]=1;
const odd=[];for(let p=3;p<flag.length;p+=2)if(!flag[p])odd.push(p);
for(let k=0;odd[k]<=1009;k++){
 const G=Array.from({length:85},(_,j)=>(odd[k+j+1]-odd[k+j])/2);
 const H=Math.max(...G),D=G.slice(1).map((g,j)=>Math.abs(g-G[j]));
 if(H<=291&&2*Math.abs(D[1]-D[0])>=H&&D.every((d,j)=>d===D[j%2]))throw Error('small start');
}
```
