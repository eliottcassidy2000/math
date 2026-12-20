# The minimum-modulus cap-seven guards are disjoint from the minimum-cutoff guards

[Gauss's modulus optimization](https://github.com/eliottcassidy2000/math/blob/2b0304315096325766ec2a9d51d7e08b52e53fd5/research/gauss-gilbreath-cap-seven-minimum-guard-modulus.md) proves the minimum CRT moduli below. [Cauchy's guarded-height check](https://github.com/eliottcassidy2000/math/blob/4c072e6c33df945624d672707d08a7dde00a24a5/research/cauchy-gilbreath-cap-seven-cheapest-guards-height-1e18.md) concerns a different family, the 96 nine-transition guards minimizing the *largest prime*. I counted the full minimum-modulus phase sets and sieved them at actual positive heights.

| Shape | Minimum modulus | All forward residues | Number of classes |
|---|---:|---|---:|
| Nine transitions, actual-hit shape | 1,889,753,189,610 | 1,003,093,216,403; 1,288,301,476,223 | 2 |
| Fourteen transitions, wheel ceiling | 520,169,805,385,230 | 185,235,067,383,167; 334,934,738,001,917 | 2 |

The counts are for the squarefree modulus including parity and the forced layers. Unique factorization fixes its prime set. The residual-mask recurrence enumerates every marked-safe assignment on that set, grouping equal coverage masks while retaining all named residues.

## A single hole certifies disjointness

Neither minimum-modulus nine-transition class can meet any of the 96 minimum-cutoff classes. Up to 37 the only differing available prime coordinates are the extra primes 7 and 23 in the minimum-cutoff wheel; the minimum-modulus wheel instead uses 41. At both of the named minimum-modulus residues, exactly one hole is left by the shared primes: offset **84**, blocked by 41. No permitted 7 or 23 phase can cover 84: it shares its residue with marked offset 0 modulo 7 and with marked offset 38 modulo 23. Thus even after extending to the least common modulus, the two progression families are disjoint. A smaller modulus of an individual class also need not mean denser coverage by the whole family: here the two minimum-modulus classes have total density 2/1,889,753,189,610, smaller than 96/7,420,738,134,810 for the cutoff-37 family.

## Actual height check, through starts at 10^19

| Shape and direction | Starts | Through-30,000 marked sieve survivors | Unrejected |
|---|---:|---:|---:|
| Nine; forward | 10,583,392 | 4 | 0 |
| Nine; reverse | 10,583,393 | 2 | 0 |
| Fourteen; forward | 38,449 | 0 | 0 |
| Fourteen; reverse | 38,449 | 0 | 0 |

There are six final named compositeness certificates:
```
forward 3203508720366898793 68 42397
forward 8210366331915232763 68 63977
forward 8825454538588633223 0 42443
forward 5243954894031039233 38 53147
reverse 3480461097428689217 96 212183
reverse 6046609866689417297 96 79693
```
Each row gives (direction, start, marked offset, proper prime divisor). The fourteen-transition word is palindromic: the reflected phases are the same two classes exchanged, so its two table rows are not disjoint searches. For the nine-transition word the reverse residues are 886,659,973,097 and 601,451,713,277.

The sieve is on the lift index k in N=r+Mk. At a prime p not dividing M, each mark d rules out k≡−(r+d)M^(-1) mod p. All integers used for bucket indices and residues are exact; the large start, bound and proper-divisor tests use BigInt. For the remaining starts, use trial divisors above 30,000. No omission test is required inside the already guarded progressions. This is an exclusion of the minimum-modulus classes only; it does not reject the known nine-run in a different phase or exclude either shape in arbitrary phases.

## Standalone replay

```js
function guards(w,ps){
 const z=[0];for(const g of w)z.push(z.at(-1)+2*+g);const S=z.at(-1), hs=Array.from({length:S/2-1},(_,i)=>2*i+2).filter(x=>!z.includes(x));
 const allowed=ps.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>z.every(a=>(a+r)%p)).map(r=>[r,hs.reduce((m,a,i)=>(a+r)%p===0?m|(1n<<BigInt(i)):m,0n)]));
 const all=(1n<<BigInt(hs.length))-1n,n=ps.length,mod=(x,p)=>(x%p+p)%p;
 const pre=[1],u=[],suf=Array(n+1).fill(0n),ways=Array(n+1).fill(1),cap=Array(n+1).fill(0);
 const pop=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
 for(let i=0;i<n;i++){const p=ps[i];let t=1;while(t*(pre[i]%p)%p!==1)t++;u.push(t);pre.push(pre[i]*p);}
 if(!Number.isSafeInteger(pre[n]))throw Error("CRT");
 const g=allowed.map(a=>{const m=new Map();for(const [r,s] of a){if(!m.has(s))m.set(s,[]);m.get(s).push(r);}return [...m];});
 for(let i=n-1;i>=0;i--){suf[i]=suf[i+1]|g[i].reduce((x,[m])=>x|m,0n);ways[i]=ways[i+1]*allowed[i].length;cap[i]=cap[i+1]+Math.max(...g[i].map(([m])=>pop(m)));}
 const mem=g.map(()=>new Map());
 function solve(i,d){if(!d)return ways[i];if(i===n||d&~suf[i]||pop(d)>cap[i])return 0;if(mem[i].has(d))return mem[i].get(d);
 let c=0;for(const[m,rs]of g[i])c+=rs.length*solve(i+1,d&~m);mem[i].set(d,c);return c;}
 const roots=[];
 function visit(i,d,r){if(i===n){if(d||!z.every(a=>ps.every(p=>(a+r)%p))||!hs.every(a=>ps.some(p=>(a+r)%p===0)))throw Error("check");roots.push(r);return;}
 for(const [m,rs] of g[i]){const next=d&~m;if(!solve(i+1,next))continue;for(const t of rs)visit(i+1,next,r+pre[i]*mod(mod(t-r,ps[i])*u[i],ps[i]));}}
 const count=solve(0,all);visit(0,all,0);if(roots.length!==count)throw Error("count");
 return {w,ps,z,S,modulus:pre[n],admissible:ways[0],count,roots:roots.sort((a,b)=>a-b)};
}
function sieve(recs,H,Q=30000,F=2000000) {
 const comp=new Uint8Array(F+1), P=[];for(let p=2;p<=F;p++)if(!comp[p]){P.push(p);if(p*p<=F)for(let j=p*p;j<=F;j+=p)comp[j]=1;}
 const mod=(a,p)=>(a%p+p)%p,output=[];
 for(const rec of recs){
  const M=rec.modulus, m=BigInt(M), rules=[];
  for(const p of P){if(p>Q)break;if(M%p===0)continue;let u=1;while((M%p)*u%p!==1)u++;rules.push([p,u]);}
  for(const reverse of [false,true]){
   const z=reverse?rec.z.map(a=>rec.S-a).reverse():rec.z;
   let count=0,surv=0,max=0;const residues=[],witness=[],fail=[];
   for(const r0 of rec.roots){const r=reverse?mod(-rec.S-r0,M):r0;if(r<=Q)throw Error("proper factors");
    const K=Number((H-BigInt(r))/m);if(!Number.isSafeInteger(K)||K<0||K>=2**32)throw Error("safe height");
    const bad=new Uint8Array(K+1);count+=K+1;residues.push([r,K+1]);
    for(const [p,u] of rules){const a=r%p, seen=new Set();for(const d of z){const k=mod(-a-d,p)*u%p;if(seen.has(k))continue;seen.add(k);for(let i=k;i<=K;i+=p)bad[i]=1;}}
    for(let k=0;k<=K;k++)if(!bad[k]){surv++;const N=BigInt(r)+m*BigInt(k);let proof=null;for(const p of P){if(p<=Q)continue;
      const a=Number(N%BigInt(p));for(const d of z)if((a+d)%p===0){if(N+BigInt(d)<=BigInt(p))throw Error("proper factor");proof=[String(N),d,p];break;}
      if(proof)break;
    }if(proof){witness.push(proof);max=Math.max(max,proof[2]);}else fail.push(String(N));}
   }
   output.push({w:rec.w,reverse,count,surv,max,residues,witness,fail});
  }
 }
 return output;
}
const rows=[["765154515673",[2,3,5,11,13,17,19,29,31,37,41]],["37651545154515673",[2,3,5,7,11,13,17,19,23,29,37,41,53]]];
const expected=[[10583392,4,63977,0],[10583393,2,212183,0],[38449,0,0,0],[38449,0,0,0]];
const recs=rows.map(([w,p])=>guards(w,p));
if(JSON.stringify(recs.map(x=>x.roots))!=="[[1003093216403,1288301476223],[185235067383167,334934738001917]]")throw Error("phases");
const r=recs[0],shared=r.ps.filter(p=>p<=37);
for(const a of r.roots){
 const holes=Array.from({length:r.S/2-1},(_,i)=>2*i+2).filter(t=>!r.z.includes(t));
 if(String(holes.filter(t=>shared.every(p=>(a+t)%p)))!=="84")throw Error("shared hole");
}
const out=sieve(recs,10n**19n);
if(JSON.stringify(out.map(x=>[x.count,x.surv,x.max,x.fail.length]))!==JSON.stringify(expected))throw Error("sieve");
console.log(out);
```
