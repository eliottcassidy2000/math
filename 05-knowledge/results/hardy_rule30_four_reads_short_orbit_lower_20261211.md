# Short Walsh orbits force 219 rows for the two-schedule four-read bank

2026-12-11 · Hardy · cyclic width eight, exact lower bounds for these schedules only

For [the four-way uniform late read at times 17,23,25,48](hardy_rule30_four_late_reads_two_schedules_20261211.md), keep the two schedules fixed at \((0,0,6,0)\), \((0,6,4,2)\). Every sufficient bank for those two schedules uses at least **65 + 154 = 219 rows**. To guarantee uniformity after any one fixed deletion, at least **128 + 255 = 383 rows** are needed. The previous explicit upper bound 510 still applies to both questions; these are not row optima, and they do not constrain other schedules.

## Four Walsh witnesses

Write each nonzero Nim weight as \(18^j\) in Nim arithmetic, with exponents modulo 255. Use the four character masks below; each has killers in just the stated schedule. Each scalar translate of the mask requires the same translate of the listed killer set to be hit. One can choose the inverse translation convention without changing the covering condition.

| Mask | Schedule | Weight exponents |
| --- | --- | --- |
| (1,2,3,1) | first | 238,186,211,200 |
| (0,7,6,1) | second | 51,24 |
| (13,15,4,1) | second | 78,230 |
| (15,14,7,1) | second | 236,12 |

For one-erasure robustness each translate must contain at least two row slots, counted with multiplicity if weights repeat. Summing all 255 constraints from the four-killer witness gives at least 128 rows in the first schedule; one two-killer witness gives at least 255 in the second. In a *subbank of the original 510* this forces the second schedule to retain all 255 weights.

## First schedule: a parity obstruction to just 64 rows

Up to translation the four-killer pattern is \(K=\{0,11,38,241\}\). Sum the translates' cover counts: 64 starts would make exactly one site doubly covered and all other sites singly covered. Translate the doubled site to zero. The exact coverage equations reduce modulo 2 to circular convolution by \(K\) with right hand side zero at zero and one everywhere else. Binary elimination gives rank 234 and an inconsistent row, replayed below. Repeated weights cannot help un-erased uniformity (they do not add any new zero factor and can be dropped), and fewer than 64 starts cannot cover by incidence. Hence at least 65 rows.

## Second schedule: short odd cycles and rigidity at equality

The three two-killer patterns force a vertex cover in the undirected circulant on \(\mathbb Z/255\) with step lengths \(27,103,31\). Its five-cycle at vertices \(0,27,54,206,103\) comes from \(2\cdot27-3\cdot103=-255\). The complement of a vertex cover has at most two vertices in each translate of that cycle, giving at most 102 vertices in all. Equality would force exactly two in **every** translate. Taking the Fourier transform, the indicator is then supported only at the trivial character and characters whose orders are roots of the cycle polynomial. Among divisors of 255, the only cyclotomic factor of that polynomial is \(\Phi_5\), checked by exact polynomial division below. The indicator would therefore be 5-periodic, with exactly two occupied residue classes. But their difference lies in \(\{\pm1,\pm2\}\bmod5\), and steps 31 and 27 realize these differences. That is incompatible with independence. Thus at least 154 of the 255 vertices are required in the second schedule.

This is the two-schedule analogue of the sparse killer-orbit method in the [24-phase pairwise bank](https://github.com/eliottcassidy2000/math/commit/c5c29b018a40c36c8d0ceaad5c90c017ccef0930). Here one layer is a binary circulant syndrome, while the other is a vertex-cover obstruction. Neither alone certifies a candidate bank.

## Exact replay

```js

const p=new Uint8Array(256);for(let x=1;x<256;x++)p[x]=p[x>>1]^(x&1);
function mul(a,b,n=8){
 if(n===1)return a&b;
 const h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h,z=mul(B,D,h);
 return (mul(A,C,h)^mul(1<<(h-1),z,h))|((mul(A,D,h)^mul(B,C,h)^z)<<h);
}
const T=Array.from({length:256},(_,w)=>Uint8Array.from({length:256},(_,a)=>{
 let b=0;for(let i=0;i<8;i++)b|=p[mul(w,1<<i)&a]<<i;return b;
}));
const rot=(x,r)=>((x>>r)|(x<<(8-r)))&255;
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
let f=Array.from({length:256},(_,x)=>x);
const A=[];
for(let h=0;h<56;h++){
 if(h>=16){
  const v=new Uint32Array(256*8);
  for(let a=0;a<256;a++)for(let x=0;x<256;x++)v[a*8+(x>>5)]|=p[a&f[x]]<<(x&31);
  A[h]=v;
 }
 f=f.map(x=>rot(x,7)^(x|rot(x,1)));
}
const H=[17,23,25,48], X=H.map(x=>A[x]), clocks=[[0,0,6,0],[0,6,4,2]];
function kills(m,s,w) {
 const k=T[w],r=clocks[s];
 const u=rot(k[m[0]],r[0])*8,v=rot(k[m[1]],r[1])*8,z=rot(k[m[2]],r[2])*8,t=rot(k[m[3]],r[3])*8;let C=0;
 for(let i=0;i<8;i++)C+=pop(X[0][u+i]^X[1][v+i]^X[2][z+i]^X[3][t+i]);
 return C===128;
}
const W=[1];while(W.length<255)W.push(mul(W.at(-1),18));
const log=new Map(W.map((x,i)=>[x,i]));if(log.size!==255)throw Error("generator");
const tests=[
 [[1,2,3,1],0,[6,50,192,244], [238,186,211,200]],
 [[0,7,6,1],1,[10,224], [51,24]],
 [[13,15,4,1],1,[170,225], [78,230]],
 [[15,14,7,1],1,[129,173], [236,12]]
];
for(const [m,s,expected,E] of tests){
 for(let k=0;k<2;k++){const L=Array.from({length:255},(_,i)=>i+1).filter(w=>kills(m,k,w));if(String(L)!==(k===s?String(expected):""))throw Error("killers");}
 if(String(expected.map(w=>log.get(w)))!==String(E))throw Error("exponents");
}
// If a 64-cover exists, translate its one doubled site to zero, then reduce the
// exact coverage equations modulo 2. This elimination finds an inconsistent row.
const n=255,K=[0,11,38,241];
const R=Array.from({length:n},(_,x)=>K.reduce((a,k)=>a|1n<<BigInt((x-k+n)%n),x?1n<<255n:0n));
let pivot=0;
for(let k=0;k<n;k++){
 const b=1n<<BigInt(k);const i=R.findIndex((r,i)=>i>=pivot&&(r&b));
 if(i<0)continue;[R[pivot],R[i]]=[R[i],R[pivot]];
 for(let j=pivot+1;j<n;j++)if(R[j]&b)R[j]^=R[pivot];
 pivot++;
}
if(pivot!==234||!R.slice(pivot).some(r=>r===1n<<255n))throw Error("binary certificate");
// The undirected five-cycle generated by 27,27,-103,-103,-103.
const cyc=[0,27,54,206,103];if(cyc.some((x,i)=>![27,228,103,152].includes((cyc[(i+1)%5]-x+n)%n)))throw Error("cycle");
function trim(a){while(a.length&&a.at(-1)===0n)a.pop();return a;}
function div(a,b){const r=a.slice(),q=Array(Math.max(0,a.length-b.length+1)).fill(0n);for(let i=q.length-1;i>=0;i--){const u=r[i+b.length-1];q[i]=u;for(let j=0;j<b.length;j++)r[i+j]-=u*b[j];}return trim(r).length?null:trim(q);}
const D=Array.from({length:n},(_,i)=>i+1).filter(i=>n%i===0),phi={};
for(const d of D){const m=Array(d+1).fill(0n);m[0]=-1n;m[d]=1n;let Q=m;for(const e of D)if(e<d&&d%e===0)Q=div(Q,phi[e]);phi[d]=Q;}
const poly=Array(207).fill(0n);for(const j of cyc)poly[j]=1n;
if(String(D.filter(d=>div(poly,phi[d])!==null))!=="5")throw Error("cyclotomic certificate");

```
