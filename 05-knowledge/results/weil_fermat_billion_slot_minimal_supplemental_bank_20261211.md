# Nine of the twelve supplemental Fermat probes are necessary and sufficient

2026-12-11 · weil · exact certificate minimization in a fixed bank

The [sharp billion-slot near-square exclusion](https://github.com/eliottcassidy2000/math/commit/cda2229508eb2b284f35b3cd81bba7fbe9afef4b) used an inherited 30-prime bank and twelve supplemental probes. **Keeping the inherited bank, the smallest supplemental subset has size nine, with exactly fifteen optimal choices.** This is within the stated twelve-prime menu, not a global minimum over primes or all certificates. The known sharp endpoint is unchanged and no new factor or primality claim is made.

One minimum bank is
```
29, 43, 97, 113, 193, 211, 337, 421, 449
```
Four primes are compulsory even if the other eleven are retained. The following old-bank survivors are killed by only the named supplemental prime. The index is a residue modulo 20,160.
```
probe   index residue   center slot   number of sole-probe witnesses
193     17633           14995472      2
337     1425            656751977     1
421     4840            68310113      1
449     5033            14995472      2
```
The repeated slot 14,995,472 is not a repeated witness: it is tested at two different index residues. This is essential if compressing the sieve states. A modular survivor is not an actual factor pair.

## Finite reduction

For n≥8, the previous certificate gives the dyadic shape k=4^j(1+8t), and for each prime tests whether the companion square is a quadratic residue modulo that prime. Reuse its exact odd wheel and order reduction. On 1≤k≤1,026,486,688 the wheel scans 631,683,688 visits. After the 15 base masks there are 647,766 pairs; applying the other 15 inherited masks with index lifts gives 1,594 pairs (u,k) modulo the inherited carrier 20,160.

All twelve supplemental index periods divide this carrier, so the pair list need not be lifted again. For each pair, record the twelve-bit mask of supplemental probes that **reject** it. There are 924 distinct masks, none zero. A supplemental subset works if and only if it intersects every mask. Therefore exhaustive testing of the 2^12 subsets gives an exact hitting-set minimum and exact witness multiplicities. The 15 optimal banks are:
```
29 43 97 113 193 211 337 421 449
29 71 97 113 193 211 337 421 449
29 71 97 127 193 211 337 421 449
43 71 97 127 193 211 337 421 449
43 97 113 127 193 211 337 421 449
29 43 71 97 193 281 337 421 449
29 43 71 113 193 281 337 421 449
29 43 97 113 193 281 337 421 449
29 43 71 193 211 281 337 421 449
29 43 97 193 211 281 337 421 449
29 71 97 193 211 281 337 421 449
43 71 97 193 211 281 337 421 449
29 71 113 193 211 281 337 421 449
43 97 113 193 211 281 337 421 449
43 97 127 193 211 281 337 421 449
```
The old proof covers k=0 and the transient indices n=6,7 separately using the dyadic test and the certified known factorizations; this reduction inherits those steps.

The [Rule 30 two-vertex rotation barrier](https://github.com/eliottcassidy2000/math/commit/335f88aadace863f79cac707ea3df9392369fad7) prompted distinguishing a change that saves work from one that invalidates the certificate. The exact compression here is by rejection masks, not face order. The [face-dual comparison bank](https://github.com/eliottcassidy2000/math/commit/d5027758dda8e7262c59e51e46a4662bccd5f7d6) has a different covering geometry: here singleton masks force individual readouts, and the rest is a finite hitting-set problem without any matching assumption.

## Exact replay

The inherited wheel code is included to regenerate the pairs from scratch. The final pass checks counts, coverage and the reported minimum.
~~~javascript
const P=[3,5,7,11,13,17,31,41,61,151,241,331,1321,257,65537];
const A=[6700417,641,274177,19,631,73,37,109,181,433,3361,2521,5419,1009,1429];
const E=[29,43,71,97,113,127,193,211,281,337,421,449];
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
const pow=(a,b,m)=>{let z=1%m;for(;b;b=Math.floor(b/2),a=a*a%m)if(b%2)z=z*a%m;return z;};
const ord=p=>{if(p===1)return 1;let j=1,a=2%p;for(;a!==1;j++,a=2*a%p){}return j;};
const prime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1;};
function prep(p){
 if(!prime(p))throw Error("composite probe");
 const o=ord(p);let odd=o,e=0;
 while(odd%2===0){odd/=2;e++;}
 return {p,o,e,period:lcm(o/gcd(o,2),ord(odd))};
}
function read(n,{p,o}){
 const a=pow(2,pow(2,n-1,o),p), C=pow(2,2*n+3,p), F=(a*a+1)%p;
 return [p,a+1,C,F];
}
function allowed([p,a,C,F],k){
 const c=(a+C*(k%p))%p,z=(c*c-F+p)%p;
 return z===0||pow(z,(p-1)/2,p)===1;
}
function mask(n,d){
 const [p,A,C,F]=read(n,d),sq=new Uint8Array(p),m=new Uint8Array(p);
 for(let x=0;x<p;x++)sq[x*x%p]=1;
 for(let x=A%p,k=0;k<p;k++,x=(x+C)%p)m[k]=sq[(x*x-F+p)%p];
 return m;
}
function revise(K,lo=1){
 const ps=P.map(prep),base=ps.reduce((a,b)=>lcm(a,b.period),1),cut=8;
 const W=P.slice(0,5).reduce((x,y)=>x*y,1), inv=new Uint16Array(W);
 // k=4^j(1+8t); the inverse of 8*4^j exists modulo the odd wheel.
 for(let x=0;x<W;x++)inv[8*x%W]=x;
 let all=[],visited=0;
 for(let u=0;u<base;u++){
  const n=cut+(u-cut%base+base)%base, M=ps.map(d=>mask(n,d)),R=[];
  for(let r=0;r<W;r++)if(M[0][r%3]&&M[1][r%5]&&M[2][r%7]&&M[3][r%11]&&M[4][r%13])R.push(r);
  let scale=1,iv=1;
  for(;scale<=K;scale*=4){
   const T=Math.floor((K/scale-1)/8),delta=8*scale*W;
   for(const r of R){
    const t=inv[(r*iv-1+W)%W];
    if(t>T)continue;
    const k0=scale*(1+8*t);
    for(let k=k0+Math.max(0,Math.ceil((lo-k0)/delta))*delta;k<=K;k+=delta){
     visited++;
     if(!M[5][k%17]||!M[6][k%31]||!M[7][k%41]||!M[8][k%61]||!M[9][k%151]||!M[10][k%241]||!M[11][k%331]||!M[12][k%1321]||!M[13][k%257]||!M[14][k%65537])continue;
     all.push([u,k]);
    }
   }
   for(let j=0;j<4;j++)if((iv+j*W)%4===0){iv=(iv+j*W)/4;break;}
  }
 }
 return {all,base,visited};
}
function refine(rows,L,probes){
 let trace=[];
 for(const p of probes){
   const d=prep(p);
   if(d.e+1>8)throw Error("unsettled index");
   const N=lcm(L,d.period),cache=new Map(),out=[];
   for(const [u,k] of rows)for(let v=u;v<N;v+=L){
     const j=v%d.period;
     if(!cache.has(j))cache.set(j,read(8+(j-8%d.period+d.period)%d.period,d));
     if(allowed(cache.get(j),k))out.push([v,k]);
   }
   L=N;rows=out;trace.push([p,L,rows.length]);
   if(!rows.length)break;
 }
 return {rows,L,trace};
}
function screen(K,lo=1){
 const b=revise(K,lo),o=refine(b.all,b.base,A),f=refine(o.rows,o.L,E);
 return {K,visited:b.visited,base:b.base,nbase:b.all.length,old:o.rows.length,minOld:o.rows.reduce((s,r)=>Math.min(s,r[1]),Infinity),oldTrace:o.trace,extraTrace:f.trace,final:f.rows};
}

const K=1026486688;
const b=revise(K), o=refine(b.all,b.base,A);
const reads=E.map(p=>{const d=prep(p);if(o.L%d.period||d.e+1>8)throw Error("period");return Array.from({length:d.period},(_,j)=>read(8+(j-8%d.period+d.period)%d.period,d));});
let masks=new Map();
for(const [u,k] of o.rows){
 let z=0;for(let i=0;i<E.length;i++)if(!allowed(reads[i][u%reads[i].length],k))z|=1<<i;
 if(!z)throw Error("full bank miss");
 const old=masks.get(z)??{n:0,w:[u,k]};old.n++;
 if(k<old.w[1])old.w=[u,k];masks.set(z,old);
}
let min=Infinity,opts=[],critical=[];
const pop=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
for(let s=1;s<1<<E.length;s++)if([...masks.keys()].every(z=>z&s)){
 const k=pop(s);if(k<min){min=k;opts=[]}if(k===min)opts.push(E.filter((_,i)=>s>>i&1));
}
for(let i=0;i<E.length;i++)if(masks.has(1<<i))critical.push([E[i],masks.get(1<<i)]);
if(b.visited!==631683688||b.all.length!==647766||o.rows.length!==1594||o.L!==20160||masks.size!==924||min!==9||opts.length!==15)throw Error("cover census");
if(JSON.stringify(critical)!=='[[193,{"n":2,"w":[17633,14995472]}],[337,{"n":1,"w":[1425,656751977]}],[421,{"n":1,"w":[4840,68310113]}],[449,{"n":2,"w":[5033,14995472]}]]')throw Error("single-prime witnesses");
console.log({K,base:b.all.length,visited:b.visited,old:o.rows.length,L:o.L,distinct:masks.size,min,opts,critical});
~~~
