# Minimum CRT modulus for the stride-eight extremal templates

The [minimum number of extra guards](https://github.com/eliottcassidy2000/math/blob/eb22a8c35e51a0daacf7a48b69dfac374fac797c/research/gilbreath-stride-eight-extremal-templates-exact-crt-guard-budgets.md) and the [minimum largest guard](https://github.com/eliottcassidy2000/math/blob/152db7ad5505fb6cc57b895b40e6520c0db740be/research/gilbreath-stride-eight-sharp-largest-crt-guard-prime.md) are two objectives. A third is the **numerical CRT modulus**, the product of the distinct guard primes including 2 for the odd starting phase.

Across all 24 admissible 25-mark no-jump templates and 136 admissible 27-mark unrestricted templates, the results are:

| Menu | Optimal guards above 23 | Extra product | Full modulus including 2 | Optimal templates |
|---|---|---:|---:|---:|
| 25 no jump | 29,31,53,61 | 2906467 | 648412064590290 | 2 |
| 27 unrestricted | 29,31,37,41,43 | 58642669 | 13082761331670030 | 8 |

Both use every odd prime through 23. **Dropping the requirement to use those eight small odd primes does not lower either global minimum.** The tie counts need no separate unrestricted recount: any equal product must have exactly the same prime factors by unique factorization. With maximum guard 43, the 25-mark menu must use all five available extras through 43: even the largest four of those extras have product below the unrestricted optimum. Thus minimizing the maximum prime instead of the modulus costs a factor 58642669/2906467 > 20 here. On the 27-mark menu the two objectives can attain their optima together.

## Certificate witnesses

The 25-mark winning template is
`0,10,18,28,36,42,52,60,66,72,82,88,96,106,112,120,130,138,148,156,162,172,180,186,192`.
For primes in ascending order through 23, use the half-address residues
`1,2,3,6,11,3,13,6`.
For its four extra primes use residues `8,4,15,23`.
A start congruent to **183025475070481** modulo the stated modulus obeys every one of those guards.

The 27-mark winning template is
`0,10,18,22,30,40,46,58,66,72,78,88,96,102,112,120,126,136,142,150,162,168,178,186,190,198,208`.
Its small-prime residues are `1,2,3,10,1,1,7,4`, and the five extras use `1,12,4,8,6`.
A start congruent to **2718896314910371** gives the corresponding CRT witness.
These are residue representatives, **not** claims that the marked values at those starts are prime. As in the source, a prime-tuples assumption would give consecutive-prime realizations.

## Why the search is exact

Use half-addresses. At a prime, a safe residue misses every marked position and covers the skipped odd positions in that residue. Keep one prime's commitment, not separate cheapest guards per hole. For primes above the largest half-address, each prime can cover any one specified hole, and only one; thus a residual set of k holes after processing the smaller primes costs exactly the product of the first k fresh primes above the span. There is no assumption of a finite supply at the optimum.

The replay enumerates small-prime residue commitments if they are required, retaining one representative per residual hole set. It then searches ascending optional primes, with each state recording unguarded holes and current product. A state reached with a product no smaller than a recorded one may be discarded. For a second lower bound, rank the remaining primes' maximum single-residue capacities and count how many of those capacities are required to cover the residual cardinality, optimistically allowing overlap to vanish. The product of the cheapest that many distinct available primes is a valid lower bound even when they are not the same primes supplying those largest capacities. This prunes but cannot remove an improvement. In the unrestricted check every prime through the span is optional, including those at most 23. The enumeration of admissible templates is adapted verbatim in substance from the [finite template census](https://github.com/eliottcassidy2000/math/blob/86f2375fe2d2ec46518bd3276028efd9b7e08010/research/gilbreath-stride-eight-fourteen-actual-primes-and-extremal-template-census.md).

```js
const gg=(a,b)=>b?gg(b,a%b):a,gcd=(a,b)=>gg(Math.abs(a),Math.abs(b));const guards=[3,5,7,11,13,17,19,23];
function layouts(n,near){
 const m=new Map();let calls=0, wheel=0, adm=0;
 for(let a=0;a<105;a++){
  const masks=Array.from({length:n},(_,j)=>[0,2,4].filter(e=>gcd(a+8*j+e,105)===1)); if(masks.some(l=>!l.length))continue;
  function rec(w){
   calls++;
   if(w.length===n){
    wheel++;
    const x=w.map((e,i)=>8*i+e-w[0]);
    if(guards.some(p=>new Set(x.map(z=>z%p)).size===p))return;
    adm++;
    const key=x.join();if(!m.has(key))m.set(key,{x,w,a});
    return;
   }
   for(const e of masks[w.length])if(!near||w.length===0||Math.abs(w.at(-1)-e)<=2)rec([...w,e]);
  }
  rec([]);
 }
 let hist={}, rev=0;
 for(const {x,w} of m.values()){
  const sw=w.slice(1).reduce((j,e,i)=>j+(e!==w[i]),0), big=w.slice(1).reduce((j,e,i)=>j+(Math.abs(e-w[i])===4),0);(hist[sw+","+big]??=0);hist[sw+","+big]++;
  if(x.map(e=>x.at(-1)-e).reverse().join()===x.join())rev++;
 }
 return [...m.values()].map(a=>a.x);
}
const primes=[];for(let p=3;p<601;p+=2)if(!primes.some(q=>p%q===0))primes.push(p);
const pc=x=>{let n=0;while(x){x&=x-1n;n++}return n};
function weighted(x,cap,mandatory){
 const X=x.map(t=>t/2),n=X.at(-1),S=new Set(X),H=[];
 for(let j=0;j<=n;j++)if(!S.has(j))H.push(j);
 const M=(1n<<BigInt(H.length))-1n;
 const mk=p=>{const R=new Set(X.map(z=>z%p)),A=Array(p).fill(0n);
  H.forEach((h,i)=>{if(!R.has(h%p))A[h%p]|=1n<<BigInt(i)});
  return [...new Set(A)].filter(m=>m);};
 const pools=primes.filter(p=>p<=n).map(p=>{
 const raw=mk(p).map(m=>[m,H.find((h,i)=>m&(1n<<BigInt(i)))%p]);
 return {p,opts:raw};});
 const small=pools.slice(0,mandatory),large=pools.slice(mandatory).filter(v=>v.opts.length);
 const bigP=primes.filter(p=>p>n), tail=[1n];for(const p of bigP)tail.push(tail.at(-1)*BigInt(p));
 let modes=new Map([[M,[]]]);
 for(const u of small){const z=new Map;for(const [m,L] of modes){
  if(!u.opts.length){z.set(m,L);continue;}
  for(const [mask,r] of u.opts){const t=m&~mask;if(!z.has(t))z.set(t,[...L,[u.p,r]]);}
 }modes=z;}
 let best=cap,winner=null,seen=large.map(()=>new Map()),nodes=0;
 const caps=large.map(u=>Math.max(...u.opts.map(([m])=>pc(m))));
 const weights=large.map(u=>BigInt(u.p));
 const remCap=[],least=[];
 for(let i=0;i<=large.length;i++){let C=caps.slice(i).sort((a,b)=>b-a);while(C.length<H.length)C.push(1);let sum=[0];for(let c of C)sum.push(sum.at(-1)+c);remCap.push(sum);
 let A=weights.slice(i).concat(bigP.map(BigInt)),T=[1n];for(let a of A)T.push(T.at(-1)*a);least.push(T);}
 function solve(i,m,w,path){
   nodes++;const k=pc(m),product=w*tail[k];
   if(product<best){best=product;const q=[];for(let j=0;j<H.length;j++)if(m&(1n<<BigInt(j))){let a=bigP[q.length];q.push([a,H[j]%a]);}winner=path.concat(q);}
   if(!m||i===large.length||w>=best)return;
   const need=remCap[i].findIndex(x=>x>=k);if(w*least[i][need]>=best)return;
   const past=seen[i].get(m);if(past!==undefined&&past<=w)return;seen[i].set(m,w);
   let uniq=new Set;
   for(const [z,r] of large[i].opts){const s=m&~z;if(s===m||uniq.has(s))continue;uniq.add(s);solve(i+1,s,w*weights[i],[...path,[large[i].p,r]]);}
   solve(i+1,m,w,path);
 }
 for(const [m,L] of [...modes].sort((a,b)=>pc(a[0])-pc(b[0])))solve(0,m,1n,L);
 return {best:String(best),winner,nodes,modes:modes.size};
}
const targets=[
  {n:25,near:true,mod:648412064590290n,P:2906467n,ties:2,
  start:183025475070481n,
  X:[0,10,18,28,36,42,52,60,66,72,82,88,96,106,112,120,130,138,148,156,162,172,180,186,192],
  ps:[3,5,7,11,13,17,19,23,29,31,53,61]},
  {n:27,near:false,mod:13082761331670030n,P:58642669n,ties:8,
  start:2718896314910371n,
  X:[0,10,18,22,30,40,46,58,66,72,78,88,96,102,112,120,126,136,142,150,162,168,178,186,190,198,208],
  ps:[3,5,7,11,13,17,19,23,29,31,37,41,43]}];
const ok=b=>{if(!b)throw Error("optimal CRT modulus mismatch");};
for(const z of targets){
 const L=layouts(z.n,z.near);
 ok(L.length===(z.near?24:136) && L.some(x=>x.join()===z.X.join()));
 ok(z.ps.reduce((a,p)=>a*BigInt(p),2n)===z.mod && z.start%2n===1n);
 for(let t=0;t<=z.X.at(-1);t+=2){
   const a=z.start+BigInt(t), safe=z.ps.every(p=>a%BigInt(p)!==0n);
   ok(safe===z.X.includes(t));
 }
 ok(L.filter(x=>weighted(x,z.P+1n,8).winner).length===z.ties);
 for(const x of L)ok(!weighted(x,z.mod/2n,0).winner);
}
```
