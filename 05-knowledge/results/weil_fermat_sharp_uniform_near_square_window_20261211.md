# The uniform Fermat near-square window has a sharp endpoint

For every n≥6, the earliest Lucas-compressed center slot that can contain any actual factor pair of F_n is at least **1,026,486,689**. Equality occurs at the known factorization of F₆, so the uniform statement is sharp: slots 0 through 1,026,486,688 are empty. The previous [certificate](https://github.com/eliottcassidy2000/math/commit/ccf777dc73abbc012fdbca805028097f7e40941a) excluded slots through 2,000,000. The new result concerns this specific near-square coordinate and does not find a new factor, prove any new compositeness result, or decide whether there is a sixth Fermat prime.

## A smaller index carrier, and an exact dyadic wheel

Let a=2^(2^(n−1)), M=2^(n+2), and write the center of a factor pair as c=a+1+(M²/2)k. By the [Lucas congruence](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf), both factors are 1 mod M; the earlier certificate derives the companion necessary square read
```
B² = 2a/M² + (a+1)k + (M²/4)k².
```
At k=0 the exponent of 2 is odd, excluding that center. In the entire positive window and n≥8, if e=v₂(k), then e≤29 and reducing the square read mod 2^(e+3) gives exactly the integer k modulo that power: at n=8 the constant already has 2-valuation 109 and the quadratic contribution has valuation 2n+2+2e≥e+3. Thus only k=4^j(1+8t), j,t≥0, need be visited. This is only a dyadic requirement, not a square certificate over the integers.

For each odd probing prime p, write o=ord_p(2)=2^v d with d odd. For n≥v+1 a sufficient index period is
```
L_p = lcm(o/gcd(o,2), ord_d(2)),   ord_1(2)=1.
```
The exponent 2^(n−1) has settled on the 2-part of o and repeats on the odd part; the center slot multiplier 2^(2n+3) advances by **two** in each index step, so its period is o/gcd(o,2), not o. The base bank's carrier drops from 480 to 240, and that of all probes used here from 40,320 to 20,160. These are certified carriers, not claims that every mask has minimal period.

For each base index, build the allowed k-residues in the odd wheel W=3·5·7·11·13. On the dyadic stratum 4^j(1+8t), each allowed k-residue r uniquely fixes t mod W, by inverting 8 and 4^j. This enumerates the exact intersection without scanning and rejecting the other dyadic strata. Now apply the ten remaining base masks to those progressions, and only lift retained pairs when the next probe grows the index carrier. The 12 added probes all divide the final carrier in the sense that their computed periods divide 20,160.

## What the passes certify

```
k range                         wheel visits    base pairs   old-bank pairs   new-bank pairs
1–1,000,000,000                   615,384,264       631,051            1,554                0
1,000,000,001–1,026,486,688        16,299,424        16,715               40                0
```
The exact first survivor of the *old* 30-prime bank in the periodic regime is k=2,351,108, in the unique index class n≡20,152 mod 20,160. It is a residue survivor, not a factor pair. The new bank deletes it and every other survivor in the displayed window. Each probe is proved prime by trial division, and its order and carrier are calculated in the replay; all probe arithmetic is within exact integer range.

For n=6,7 use the [published prime factors](https://www.fermatsearch.org/factors/faclist.php), certified independently below by a 38-node recursive Pratt replay and exact product. Both targets are products of two distinct primes, so each has a single nontrivial unordered pair; its slot is 1,026,486,689 for n=6 and 21,621,152,351,863,241 for n=7. The trivial pair has strictly larger center because pq+1−p−q=(p−1)(q−1)>0. This proves the transient cases and supplies the sharp endpoint.

## Three related steps

- [The earlier Fermat period certificate](https://github.com/eliottcassidy2000/math/commit/ccf777dc73abbc012fdbca805028097f7e40941a) provides the baseline; this replay locates the first place its original bank stops excluding every index.
- [Profinite pivot phase prescriptions](https://github.com/eliottcassidy2000/math/commit/7ae897659139094cfb6d3ffbb85c19a99f88db05) also combine an odd modulus with a dyadic stratum without sweeping all dyadic phases. Here the CRT identifies one t-progression per wheel residue rather than building a tournament.
- [The shrinking Pollock cap](https://app.slack.com/archives/C0CR5PHT4LR/p1796989323346539) checks the actual endpoint rather than inferring it from a macroscopic limiting law. Here exact factorization at the two transient indices closes the sharp endpoint without extrapolating any sieve density.

## Exact replay (Node.js)

```javascript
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

const factTree=[["274177",[["2",8],["3",2],["7",1],["17",1]]],["3",[["2",1]]],["7",[["2",1],["3",1]]],["17",[["2",4]]],["67280421310721",[["2",8],["5",1],["47",1],["373",1],["2998279",1]]],["5",[["2",2]]],["47",[["2",1],["23",1]]],["23",[["2",1],["11",1]]],["11",[["2",1],["5",1]]],["373",[["2",2],["3",1],["31",1]]],["31",[["2",1],["3",1],["5",1]]],["2998279",[["2",1],["3",2],["166571",1]]],["166571",[["2",1],["5",1],["16657",1]]],["16657",[["2",4],["3",1],["347",1]]],["347",[["2",1],["173",1]]],["173",[["2",2],["43",1]]],["43",[["2",1],["3",1],["7",1]]],["59649589127497217",[["2",9],["116503103764643",1]]],["116503103764643",[["2",1],["7",1],["449",1],["18533742247",1]]],["449",[["2",6],["7",1]]],["18533742247",[["2",1],["3",3],["181",1],["1896229",1]]],["181",[["2",2],["3",2],["5",1]]],["1896229",[["2",2],["3",2],["52673",1]]],["52673",[["2",6],["823",1]]],["823",[["2",1],["3",1],["137",1]]],["137",[["2",3],["17",1]]],["5704689200685129054721",[["2",9],["3",5],["5",1],["12497",1],["733803839347",1]]],["12497",[["2",4],["11",1],["71",1]]],["71",[["2",1],["5",1],["7",1]]],["733803839347",[["2",1],["3",1],["2203",1],["55515497",1]]],["2203",[["2",1],["3",1],["367",1]]],["367",[["2",1],["3",1],["61",1]]],["61",[["2",2],["3",1],["5",1]]],["55515497",[["2",3],["6939437",1]]],["6939437",[["2",2],["7",1],["139",1],["1783",1]]],["139",[["2",1],["3",1],["23",1]]],["1783",[["2",1],["3",4],["11",1]]]];
function small(){
 const pow=(a,b,m)=>{let x=1n;for(;b;b>>=1n,a=a*a%m)if(b&1n)x=x*a%m;return x;};
 const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
 const proofs=new Map(factTree),passed=new Set(["2"]);
 function prove(P){
  if(passed.has(P))return;
  const p=BigInt(P),fs=proofs.get(P);
  let m=1n;for(const [q,e] of fs){prove(q);m*=BigInt(q)**BigInt(e);}
  if(m!==p-1n)throw Error("incomplete Pratt factorization");
  for(let g=2n;g<120n;g++)if(pow(g,p-1n,p)===1n&&fs.every(([q])=>gcd(pow(g,(p-1n)/BigInt(q),p)-1n,p)===1n)){passed.add(P);return;}
  throw Error("no Pratt generator");
 }
 const values=[];
 for(const [n,p,q] of [[6,"274177","67280421310721"],[7,"59649589127497217","5704689200685129054721"]]){
  prove(p);prove(q);
  const a=1n<<BigInt(2**(n-1)),F=a*a+1n,step=1n<<BigInt(2*n+3);
  if(BigInt(p)*BigInt(q)!==F||BigInt(p)===BigInt(q))throw Error("factor replay");
  const c=(BigInt(p)+BigInt(q))/2n,delta=c-a-1n;
  if(delta<0n||delta%step)throw Error("slot");
  values.push([n,String(delta/step)]);
 }
 return {values,certified:passed.size};
}

const lower=screen(1000000000), upper=screen(1026486688,1000000001);
const b=revise(2351108), old=refine(b.all,b.base,A);
const s=small();
if(lower.base!==240 || lower.visited!==615384264 || lower.nbase!==631051 || lower.old!==1554 || lower.minOld!==2351108 || lower.final.length)throw Error("lower range");
if(upper.visited!==16299424 || upper.nbase!==16715 || upper.old!==40 || upper.final.length)throw Error("upper range");
if(old.L!==20160 || JSON.stringify(old.rows)!=="[[20152,2351108]]")throw Error("old-bank frontier");
if(s.certified!==38 || JSON.stringify(s.values)!=='[[6,"1026486689"],[7,"21621152351863241"]]')throw Error("transient endpoint");
console.log({lower,upper,old,s});

```
