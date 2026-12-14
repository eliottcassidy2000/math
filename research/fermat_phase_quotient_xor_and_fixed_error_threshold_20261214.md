# Fermat quotient bits: exact fixed and adaptive read prices

For the large prime in the [Fermat phase problem](https://github.com/eliottcassidy2000/math/blob/26839eb051c8015f5ef3eb76d4f0646e285f426f/research/fermat_phase_one_error_forces_large_bank_interleaving_20261214.md), write j=4b+c for its 64 local phases. Ask for the canonical quotient b, without knowing c or querying the small prime.

* Across **all 274,177 physical large-prime slots**, no XOR of two distinct slots is a quotient-only bit.
* On the chosen ten-slot bank, a fixed noiseless batch needs exactly **five** reads for any nonconstant quotient-only bit and **eight** for the whole quotient. Adaptivity gets the whole quotient in **six**.
* If one raw reply may be wrong, reading all ten slots once cannot recover even a nonconstant quotient-only bit. Allowing rereads, the exact fixed costs are **14** for a nonconstant quotient bit and **24** for the quotient. The exact adaptive cost for the whole quotient is **11**.

These are large-prime-only quotient results, not a resolution of the 19–20 full CRT bracket or a primality statement.

## XOR and optimal fixed batches

In each block of four phases, keep the three XORs of the other phases with a marked first phase. This is a marked K4 star. A slot's 48 relative bits vanish exactly when it is a quotient function. Two slots can XOR to such a function exactly when their relative-bit signatures agree. The physical scan finds all signatures distinct.

For a fixed batch, join two of the 16 quotients if any two words from their blocks can generate the same transcript, i.e. their queried Hamming distance is at most zero or two according to the noise allowance. Exactly the reports constant on connected components are recoverable. For subsets of distinct slots of sizes 0 through 10, the maximal component counts are respectively
```
no error :  1 1 1 1 1 2 6 13 16 16 16
one error:  1 1 1 1 1 1  1  1  1  1  1
```
Multiplicity three is sufficient to model all larger multiplicities. Let (Z,M1,M2) mark slots used zero, one, or two times, with all remaining slots used three times. A disagreement costs at most two iff it lies in Z plus at most one low-cost slot or two M1 slots. Build conflict graphs by union over such raw disagreement subsets. There are 37 minimizing vectors of cost 14 for some bit and two of cost 24 for full recovery. Witness triples are (1,286,704) and (0,768,10).

## Adaptive replay

Track the exact sets Z,O of local labels consistent with zero or one wrong answers, respectively, and branch on all ten slots, including repeats. A terminal state has at most one quotient among the surviving labels. With r questions left, if z quotients have a clean representative and c quotients survive altogether then r·z+c≤2^r is necessary: choose one representative per quotient, with clean preferred, and use disjoint transcript spheres across different quotients. Update the clean and spent sets exactly on each answer. A query with an unchanged feasible successor cannot improve worst-case depth. For no errors put all initial labels in O. The replay rejects depths five and ten and accepts six and eleven respectively. This is a worst-case result with the wrong bit anywhere, not a simulation on truthful paths.

The arithmetic table is the same as in [the original twenty-read result](https://github.com/eliottcassidy2000/math/blob/5f1f16b8c3f3e43eca69ae608d954a940086eb63/research/ramanujan_fermat_phase_twenty_adaptive_reads_20261214.md). The quotient b groups consecutive blocks of four; the CRT class c is the residue modulo four.

```js
{
const p=274177,sq=new Uint8Array(p),cs=[];
for(let i=0;i<p;i++)sq[i*i%p]=1;
for(let i=0,c=2**19%p;i<64;i++,c=4*c%p)cs.push(c);
const seen=new Map;let repeat=0,nontrivial=0,complement=0,first=null,max=0;
for(let k=0;k<p;k++){
 let y=0,s=0;
 for(let j=0;j<64;j+=4){
  let z=(2+cs[j]*k)%p,b=sq[(z*z-2+p)%p];
  y=2*y+b;
  for(let i=1;i<4;i++){z=(2+cs[j+i]*k)%p;s=2*s+(b^sq[(z*z-2+p)%p]);}
 }
 const prev=seen.get(s);
 if(prev===undefined)seen.set(s,[y,k,1]);
 else {
  repeat++;prev[2]++;max=Math.max(max,prev[2]);
  if(prev[0]!==y){if((prev[0]^y)===65535)complement++;else{nontrivial++;first??=[prev[1],k,prev[0]^y];}}
 }
}
if(seen.size!==p||repeat)throw Error('quotient relative mask collision');
}


function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}


const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];

function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}
const w1=words(2521,1260,1260,A),w2=words(274177,128,64,B),W=[];
for(let i=0;i<w1.length;i++)for(let j=i%4;j<w2.length;j+=4)W.push(w1[i]|w2[j]<<A.length);
if(W.length!==20160||new Set(W).size!==W.length)throw Error("CRT");


{
let out=[];
for(const errs of [0,1]) {
 let best=Array.from({length:11},()=>({max:0,n:0,best:null}));
 for(let S=0;S<1024;S++){
   const p=Array.from({length:16},(_,i)=>i);
   const root=i=>p[i]===i?i:(p[i]=root(p[i]));
   for(let i=0;i<64;i++)for(let j=i+1;j<64;j++)if((i>>2)!==(j>>2)&&pop((w2[i]^w2[j])&S)<=2*errs)p[root(i>>2)]=root(j>>2);
   const o=best[pop(S)],c=new Set(p.map((v,i)=>root(i))).size;
   if(c>o.max)Object.assign(o,{max:c,n:1,best:S});else if(c===o.max)o.n++;
 }
 out.push(best);
}
if(String(out[0].map(x=>x.max))!=='1,1,1,1,1,2,6,13,16,16,16'||out[1].some(x=>x.max!==1))throw Error('component counts');}
{
const raw=Array.from({length:1024},()=>new Uint16Array(16));
for(let i=0;i<64;i++)for(let j=i+1;j<64;j++)if((i>>2)!==(j>>2)){
 const a=i>>2,b=j>>2,m=w2[i]^w2[j];
 raw[m][a]|=1<<b;raw[m][b]|=1<<a;
}
for(let bit=1;bit<1024;bit*=2)for(let m=0;m<1024;m++)if(m&bit)
 for(let j=0;j<16;j++)raw[m][j]|=raw[m^bit][j];
const any=raw.map(a=>a.some(Boolean));
const conn=(board)=>{
 let Seen=1,Q=1;
 while(Q){let b=Q&-Q;Q^=b;let i=31-Math.clz32(b);Q|=board[i]&~Seen;Seen|=Q;}
 return Seen===65535;
};
const c=raw.map(a=>conn(a));
let best1=30,best16=30,v1,v16,n1=0,n16=0;
function rec(i,Z,M1,M2,price){
 if(price>best1&&price>best16)return;
 if(i===10){
  let bans=[Z];
  for(let m=M1|M2;m;m&=m-1)bans.push(Z|(m&-m));
  for(let m=M1;m;m&=m-1)for(let n=m^(m&-m);n;n&=n-1)bans.push(Z|(m&-m)|(n&-n));
  if(price<=best16&&!bans.some(b=>any[b])){if(price<best16){best16=price;v16=[Z,M1,M2];n16=0;}n16++;}
  if(price<=best1&&!bans.some(b=>c[b])){
   let board=new Uint16Array(16);for(let b of bans)for(let i=0;i<16;i++)board[i]|=raw[b][i];
   if(!conn(board)){if(price<best1){best1=price;v1=[Z,M1,M2];n1=0;}n1++;}
  }
  return;
 }
 const q=1<<i;
 rec(i+1,Z|q,M1,M2,price);
 rec(i+1,Z,M1|q,M2,price+1);
 rec(i+1,Z,M1,M2|q,price+2);
 rec(i+1,Z,M1,M2,price+3);
}
rec(0,0,0,0,0);
if(best1!==14||best16!==24||n1!==37||n16!==2)throw Error('repeated minima');
}
{
const Bm=Array.from({length:10},(_,i)=>w2.reduce((x,w,j)=>x|((w>>i&1)?1n<<BigInt(j):0n),0n)),ALL=(1n<<64n)-1n;
function solve(D,lie){
 let calls=0;const good=new Map;
 const pops=x=>{let c=0;while(x){x&=x-1n;c++;}return c;};
 const bc=x=>{x|=x>>2n;x|=x>>1n;return pops(x&0x1111111111111111n);};
 function go(Z,O,r){
  calls++;const c=bc(Z|O),z=bc(Z);if(c<=1)return true;
  if(!r||r*z+c>2**r)return false;
  let key=(BigInt(r)<<128n)|(Z<<64n)|O;if(good.has(key))return good.get(key);
  let qs=[];
  for(let i=0;i<10;i++){let m=Bm[i],n=ALL^m,z1=Z&m,z0=Z&n,o1=O&m,o0=O&n;
   if(lie){o1|=z0;o0|=z1;}if(z1===Z&&o1===O||z0===Z&&o0===O)continue;
   const max=Math.max((r-1)*bc(z0)+bc(z0|o0),(r-1)*bc(z1)+bc(z1|o1));
   if(max<=2**(r-1))qs.push([max,z0,o0,z1,o1]);
  }
  qs.sort((a,b)=>a[0]-b[0]);
  for(let [_,z0,o0,z1,o1] of qs)if(go(z0,o0,r-1)&&go(z1,o1,r-1)){good.set(key,true);return true;}
  good.set(key,false);return false;
 }
 let v=go(lie?ALL:0n,lie?0n:ALL,D);return [v,calls,good.size];
}

if(solve(5,false)[0]||!solve(6,false)[0]||solve(10,true)[0]||!solve(11,true)[0])throw Error('adaptive bounds');}
```
