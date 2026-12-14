# Physical Fermat slots fall short of balanced quotient cuts

**Exact finite lower bound.** In the 64-phase bank at `p=274177`, with quotient classes `floor(j/4)` and the twelve retained slots of the [nested-cut staircase](https://github.com/eliottcassidy2000/abstract-structures/blob/996352445b37e7f527b6f9fbaa2a0bebfa6b16fc/abstract-concepts/fermat-phase-quotient/nested-cut-staircase.md), a physical new slot cuts at most **994** of the 1,920 cross-class phase pairs. Arbitrary quotient-only answers could cut 1,024. A weighted variant yields a linear coefficient at least `4864/1255 = 3.875697...` against the arbitrary-query coefficient 15/4. Respecting distinct raw slots gives **379** additional slots for 100 errors (the nested witness gives 368), and **3,884** for 1,000. These are lower bounds, not achievable bank sizes or adaptive bounds. Since the inventory is finite, the coefficient describes a linear obstruction, not an infinite-error limit.

## Count all physical phase pairs, not one phase per quotient

A column with v_b ones in block b and total t ones pays exactly
```
t(64-t) - sum_b v_b(4-v_b).
```
The second term removes within-class pairs, which are not required for quotient recovery. This exposes why balanced query cuts in the relaxation are not physically available: mixed blocks pay an explicit penalty. It is the weighted-cut method from the [named pairwise gap archive](https://github.com/eliottcassidy2000/math/blob/3eb82434bab859434a69207e52a56fd1bc1d8f7e/01-canon/theorems/THM-426-signed-pairwise-gap-is-a-cut-of-Kn.md), but here the cut family is a finite answer table rather than all possible binary columns. The [quotient-only obstruction](https://github.com/eliottcassidy2000/math/blob/3550f81198995facd9707376db3958a098706627/research/fermat_phase_19_product_relaxation_and_raw_slot_obstruction_20261214.md) already shows every nonzero column has at least ten minority entries in all blocks together, so the penalty is at least 20 and a cut is at most 1,004. The exact scan improves this to 994.

The 12 retained columns supply 11,572 cross-pair disagreements. Each cross-class pair needs at least 2s+1 final disagreements to recover its quotient after s wrong replies. Thus the uniform bound, even allowing repetitions, is `m >= ceil((3840s−9652)/994)`. In the distinct-slot model use the sum of the m largest unused cuts instead. The largest unused cut 994 occurs in exactly 96 slots; the next cut 992 occurs in 128 slots.

## Weight the circular phase lags

Assign the following positive weights to lags 1 through 32, retaining only pairs in different quotient blocks:
```
4,5,4,5,5,5,5,5,5,5,5,5,5,6,6,5,
5,5,5,5,5,5,5,4,6,5,5,5,5,6,5,5
```
The total pair weight is 9,728; the retained bank pays 58,626; the maximum unused weighted cut is 5,020 (64 actual slots). Therefore `m >= ceil((19456s−48898)/5020)`, or the stronger weighted top-m rule below. The weights were chosen by coordinate search; only the exhaustive integer replay is used as a certificate, and no claim of optimal weighting is made.

If the original 21 small-prime slots remain as a fixed side bank, reduce the demanded distance for each cross-residue pair by the *minimum* small-prime distance between those two residue classes. CRT lets that minimizing pair of small-prime phases glue to the specified large-prime pair. For same-residue pairs choose the identical small phase, so there is no credit. This subtracts 2,640 from the uniform required sum, or 13,520 from the weighted required sum. No extra small-prime additions are allowed in this version.

| Error budget s | Large bank alone, max of these two certificates | With the fixed small side bank |
|---:|---:|---:|
| 9 | 26 | 23 |
| 12 | 37 | 35 |
| 20 | 68 | 66 |
| 50 | 185 | 182 |
| 100 | 379 | 376 |
| 500 | 1,934 | 1,931 |
| 1,000 | 3,884 | 3,881 |

At low budgets the nested few-label witnesses can be stronger. These full-multipartite pair bounds complement them. Multiplication of a raw slot by 256 shifts phases by four; it preserves the block partition and the circular lags. The replay counts each physical slot once, multiplying by the orbit length rather than treating rotations as one usable slot. Every retained slot is then removed from each histogram individually.

## Exact JavaScript replay

```js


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



const N=274177,Q=[...B,133547,135026],WGT=[4,5,4,5,5,5,5,5,5,5,5,5,5,6,6,5,5,5,5,5,5,5,5,4,6,5,5,5,5,6,5,5],sq=new Uint8Array(N),seen=new Uint8Array(N);
for(let x=0;x<N;x++)sq[x*x%N]=1;
const C=Array.from({length:64},(_,i)=>sqpow(2,2*(i+8)+3,N));
const pairs=[];let TW=0,TS=0,SU=0;
let sm=Array.from({length:4},()=>Array(4).fill(31));
for(let i=0;i<w1.length;i++)for(let j=i+1;j<w1.length;j++)if(i%4!==j%4){const a=i%4,b=j%4;sm[a][b]=sm[b][a]=Math.min(sm[a][b],pop(w1[i]^w1[j]));}
for(let i=0;i<64;i++)for(let j=i+1;j<64;j++)if(i>>2!==j>>2){
 const w=WGT[Math.min(j-i,64-j+i)-1];pairs.push([i,j,w]);TW+=w;
 if(i%4!==j%4){TS+=w*sm[i%4][j%4];SU+=sm[i%4][j%4];}
}
function v(k){const a=C.map(c=>{const y=(2+k*c)%N;return sq[(y*y-2+N)%N];});let u=0,w=0;for(const [i,j,z] of pairs)if(a[i]!==a[j]){u++;w+=z;}return [u,w];}
let H=[new Uint32Array(1025),new Uint32Array(5500)],init=[0,0];
for(let k=0;k<N;k++)if(!seen[k]){
 let a=k,m=0;do{seen[a]=1;m++;a=a*256%N;}while(a!==k);
 const p=v(k);for(let j=0;j<2;j++)H[j][p[j]]+=m;
}
for(const k of Q){const p=v(k);for(let j=0;j<2;j++){init[j]+=p[j];H[j][p[j]]--;}}
function need(T,h,d,s,credit=0){let n=0,L=T*(2*s+1)-d-credit;if(L<=0)return 0;
 for(let i=h.length-1;i>0;i--)if(h[i]){const j=Math.min(h[i],Math.ceil(L/i));L-=i*j;n+=j;if(L<=0)return n;}return null;
}
const M=H.map(h=>h.findLastIndex(x=>x>0));const out={TW,TS,SU,init,M,counts:M.map((m,i)=>H[i][m]),bounds:[2,9,12,20,50,100,500,1000].map(s=>[s,...H.map((h,i)=>need(i?TW:1920,h,init[i],s)),...H.map((h,i)=>need(i?TW:1920,h,init[i],s,i?TS:SU))])};
if(JSON.stringify(out)!=='{"TW":9728,"TS":13520,"SU":2640,"init":[11572,58626],"M":[994,5020],"counts":[96,64],"bounds":[[2,0,0,0,0],[9,26,26,23,23],[12,37,37,34,35],[20,68,68,65,66],[50,184,185,181,182],[100,378,379,375,376],[500,1934,1934,1931,1931],[1000,3884,3882,3881,3879]]}')throw Error(JSON.stringify(out));
```


## The weighted slope holds even allowing new slots at either prime

To obtain a common witness set for both banks, choose one small-prime phase for each residue, namely `(440,145,406,255)` in residue order `(0,1,2,3)`, and pair it by CRT with each of the sixteen large-prime phases of that residue. These are 64 global phases, 4 for each quotient label. For a small-prime slot, its answer on this set depends only on the four residues. Unweighted, it pays at most 960; weighted, testing the sixteen binary residue cuts gives a maximum of 4,960. These are below the large-prime capacities 994 and 5,020 respectively. The retained 21 small slots contribute 5,040 or 25,776 to the two certificates. Unlike the fixed-side-bank calculation above, this witness leaves all new small slots available.

The mixed-bank linear bound is therefore `m >= ceil((19456s−74674)/5020)`, with the same improved coefficient 4864/1255. The combined distinct-slot histogram (include both banks and remove each retained slot) gives at least **21** additions at nine errors, **373** at 100, and **1,929** at 500. The [independent unweighted mixed certificate](https://github.com/eliottcassidy2000/math/blob/fef96827f3facc4ea75b29e5cb03d854998348b2/research/fermat_phase_physical_cross_block_cut_ceiling.md) also gives 373 and 1,929 at the last two examples. The gain here is the stronger linear coefficient with both banks allowed, not a better value at every finite budget.

```js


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



const N=274177,Q=[...B,133547,135026],WGT=[4,5,4,5,5,5,5,5,5,5,5,5,5,6,6,5,5,5,5,5,5,5,5,4,6,5,5,5,5,6,5,5],sq=new Uint8Array(N),seen=new Uint8Array(N);
for(let x=0;x<N;x++)sq[x*x%N]=1;
const C=Array.from({length:64},(_,i)=>sqpow(2,2*(i+8)+3,N));
const pairs=[];let TW=0,TS=0,SU=0;
let sm=Array.from({length:4},()=>Array(4).fill(31));
for(let i=0;i<w1.length;i++)for(let j=i+1;j<w1.length;j++)if(i%4!==j%4){const a=i%4,b=j%4;sm[a][b]=sm[b][a]=Math.min(sm[a][b],pop(w1[i]^w1[j]));}
for(let i=0;i<64;i++)for(let j=i+1;j<64;j++)if(i>>2!==j>>2){
 const w=WGT[Math.min(j-i,64-j+i)-1];pairs.push([i,j,w]);TW+=w;
 if(i%4!==j%4){TS+=w*sm[i%4][j%4];SU+=sm[i%4][j%4];}
}
function v(k){const a=C.map(c=>{const y=(2+k*c)%N;return sq[(y*y-2+N)%N];});let u=0,w=0;for(const [i,j,z] of pairs)if(a[i]!==a[j]){u++;w+=z;}return [u,w];}
let H=[new Uint32Array(1025),new Uint32Array(5500)],init=[0,0];
for(let k=0;k<N;k++)if(!seen[k]){
 let a=k,m=0;do{seen[a]=1;m++;a=a*256%N;}while(a!==k);
 const p=v(k);for(let j=0;j<2;j++)H[j][p[j]]+=m;
}
for(const k of Q){const p=v(k);for(let j=0;j<2;j++){init[j]+=p[j];H[j][p[j]]--;}}
function need(T,h,d,s,credit=0){let n=0,L=T*(2*s+1)-d-credit;if(L<=0)return 0;
 for(let i=h.length-1;i>0;i--)if(h[i]){const j=Math.min(h[i],Math.ceil(L/i));L-=i*j;n+=j;if(L<=0)return n;}return null;
}
const An=[440,145,406,255],UW=[...Array(4)].map(()=>Array(4).fill(0)),WW=UW.map(r=>r.slice());
for(const [i,j,w] of pairs){let a=i%4,b=j%4;if(a>b)[a,b]=[b,a];UW[a][b]++;WW[a][b]+=w;}
const retained=[0,0],banks=[UW,WW];for(let s=0;s<2;s++)for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)retained[s]+=banks[s][a][b]*pop(w1[An[a]]^w1[An[b]]);
const qsq=new Uint8Array(2521);
for(let x=0;x<2521;x++)qsq[x*x%2521]=1;
const boards=An.map(n=>board(2521,1260,n+8)),smallTop=[0,0];
for(let k=0;k<2521;k++){
 const v=boards.map(([a,c])=>{const x=(a+1+c*k)%2521;return qsq[(x*x%2521-(a*a+1)%2521+2521)%2521];});
 for(let i=0;i<2;i++){let d=0;for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)if(v[a]!==v[b])d+=banks[i][a][b];smallTop[i]=Math.max(smallTop[i],d);if(!A.includes(k))H[i][d]++;}
}
const out={retained,smallTop,mixed:[9,12,20,50,100,500,1000].map(s=>[s,...H.map((h,i)=>need(i?TW:1920,h,init[i],s,retained[i]))])};
if(JSON.stringify(out)!=='{"retained":[5040,25776],"smallTop":[960,4960],"mixed":[[9,20,21],[12,32,32],[20,63,63],[50,179,179],[100,373,373],[500,1929,1929],[1000,3879,3877]]}')throw Error(JSON.stringify(out));
```
