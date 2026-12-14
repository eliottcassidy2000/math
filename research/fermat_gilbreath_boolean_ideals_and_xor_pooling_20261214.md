# Boolean masks and the exact price of local XOR pooling

Keep the same two consecutive-prime prefixes, the same target of 35 payments and the same even next-gap cap of 72 used in the [fixed Young](https://github.com/eliottcassidy2000/math/blob/d34af82cceea3fd52df36f6146c05d0d49e4b220/research/fermat_gilbreath_pascal_geometry_exact_rank_and_young_cap_20261214.md) and [fixed plane-partition](https://github.com/eliottcassidy2000/math/blob/37c39ed11d2fda7e9ada9766f7c76971e91720d4/research/fermat_gilbreath_optimal_plane_partition_gap_mask_20261214.md) calibrations. A payment is a named parity output equal to 1 on the actual tape. The data used to certify that named output must still recover it from arbitrary assignment of the individual raw bits, not just from this known tape.

| Last prime | Original fixed-frame cells | Optimal individual-read Boolean ideal | Exact queries per lane with at most two inputs, on that named mask | Smallest fan-in permitting 35 queries on that mask |
|---:|---:|---:|---:|---:|
| 38,891 | 49 | 40 | 37 | 4 |
| 84,047 | 52 | 47 | 41 | 4 |

At 38,891, keeping the staircase shape but permuting the eight address bits yields an intermediate optimum **42**, across 20,160 permutations modulo transposition. Widths (16,8,5,4,3,3,3,0,…) in one optimal frame have 35 payments, with x bits (1,7,2,3) and y bits (4,6,0,5), increasing significance.

There are 16 disjoint raw-bit lanes per cell. Thus the individual-read costs are 640 and 752 raw bits. For the fixed displayed masks the two-input modes use 592 or 656 returned parity bits; four-input mode reaches 560 returned parity bits, the rank bound. A returned XOR is **not** an individual input read: it still requires physical access to its source bits somewhere. The locality optima are for these specified 35-output sets, not for choosing arbitrary other masks to favor a particular XOR gate arity.

## Individual observations: Boolean ideal and a dual matching

The Pascal coefficient from v to u is 1 exactly when v is a submask of u. Recovering named outputs by individual raw bit queries thus costs the size of their downward closure, with 16 disjoint sources per address. Including the extra outputs inside the closure costs nothing. We may therefore minimize over Boolean ideals I containing at least 35 paid addresses.

Match paid addresses to unpaid submasks with capacity c per unpaid address. If U paid addresses are unmatched globally then every ideal with w paid and z unpaid satisfies w≤U+cz, since a matched paid element in the ideal forces its assigned submask into the ideal. At 38,891 the replay matches 119 of 135 paid addresses with c=4; at 84,047 it matches 261 of 273 with c=2. Hence 35 paid addresses need at least 5 or 12 unpaid, respectively. The displayed mask generators in the replay attain both bounds.

For the reassigned staircase, minimize over nonincreasing row widths. Dynamic programming retains the preceding width and the outstanding payment quota; a suffix minimum of predecessor widths handles the order inequality. Then take the minimum over the address-bit permutations modulo transposing x and y. No permutation changes the prime tape or its chronology.

## Two-input observations: disjoint kernel supports

For an arbitrary binary target matrix T on N essential inputs, a query supported on two coordinates is a graph edge; a one-coordinate query is an edge to a fixed-zero root. An ungrounded connected component C leaves its indicator 1_C invisible, and a grounded component leaves no ambiguity. Thus every ungrounded component intersecting the essential inputs must have its indicator in ker T. Conversely any set of mutually disjoint nonempty kernel supports gives one ungrounded tree per support; ground the remaining inputs. Hinting at outside or irrelevant inputs cannot lower the count: after restricting to the essential variables, an edge with one outside endpoint becomes a singleton or vanishes. The exact optimum is
```
N - maximum number of mutually disjoint nonempty supports of ker T.
```
This also explains additivity on the sixteen lanes, even if a physical query can cross lanes: a kernel support in the direct sum splits into kernel supports on its nonempty lane intersections.

For a Boolean ideal the full zeta transform squares to the identity over F2: its squared entry is the number of points in a Boolean interval, odd precisely on the diagonal. Hence the paid-output map has a kernel basis consisting of the upper cones of the unpaid cells (each restricted to the ideal). Enumerate 2^5 or 2^12 kernel words. Inclusion-minimal nonempty supports suffice for packing because each chosen support can be shrunk to such a support. There are 24 and 1486 minimal supports, and the maximum disjoint packings have size 3 and 6. Spanning trees on the packing blocks are the required two-input queries.

## Four inputs are necessary and sufficient to meet the dimension bound

With exactly 35 queries, every query vector must already lie in the 35-dimensional paid row space. Test this by dotting against the kernel cone basis. Enumerating vectors of weight at most 1, 2, 3, 4 yields span ranks (0,31,31,35) and (0,18,18,35). The repetition at weight three has a conceptual reason: the all-ones raw vector belongs to the kernel, because paid addresses are nonzero and every nonzero address has an even submask count. Thus all useful row-space vectors have even weight. Mixing lanes cannot improve the fan-in threshold: projection back to a lane cannot increase the weight and must itself lie in the paid row space. At weight four an independent spanning subset of 35 vectors is a certificate.

The direct fold independently checks every positive even trial up to 72 on both actual prefixes (actual next gaps 12 and 6). The late integer deficit remains a separate check. None of these optimizations extends that cap or controls arbitrary prime prefixes.

## Replay (JavaScript)

```js
function audit(n, L, max, cap){
const p=[],s=new Uint8Array(20*n),H=n/L-1;
for(let x=2;p.length<n+2;x++)if(!s[x]){p.push(x);for(let z=x*x;z<s.length;z+=x)s[z]=1;}
const row=new Uint8Array(L);
for(let v=0;v<L;v++)for(let q=H;;q=(q-1)&H){row[v]^=((p[n-q*L-v]-1)/2)&1;if(!q)break;}
for(let j=1;j<L;j*=2)for(let u=0;u<L;u++)if(u&j)row[u]^=row[u^j];
let d=Array.from({length:n},(_,i)=>p[i+1]-p[i]),edge=[],G=Math.max(...d);
while(d.length){edge.push(d.at(-1));d=d.slice(1).map((x,i)=>Math.abs(x-d[i]));}
for(let u=0;u<L;u++)if(row[u]!==((edge[H*L+u-1]>>1)&1))throw Error("physical tape");
let tail=0,def=-Infinity;
for(let r=n-2;r>=H*L-1;r--){def=Math.max(def,edge[r]-tail);if(edge[r]&2)tail+=2;}
if(G!==72||def!==2||edge.at(-1)!==1)throw Error("missing suffix certificate");
for(let h=2;h<=G;h+=2)if(edge.reduce((u,c)=>Math.abs(u-c),h)!==1)throw Error("direct fold");
const I=new Set();
for(let u of max)for(let v=u;;v=(v-1)&u){I.add(v);if(!v)break;}
const bank=Array.from({length:L},()=>[]), unmatched=[];
function place(u,seen){for(let v=u;;v=(v-1)&u){if(!row[v]&&!seen[v]){seen[v]=1;let q=bank[v];if(q.length<cap){q.push(u);return true;}for(let j=0;j<cap;j++)if(place(q[j],seen)){q[j]=u;return true;}}if(!v)return false;}}
for(let u=0;u<L;u++)if(row[u]&&!place(u,new Uint8Array(L)))unmatched.push(u);
const used=bank.flat().concat(unmatched), paid=row.reduce((a,b)=>a+b,0);
if(new Set(used).size!==paid||used.length!==paid||bank.some((a,v)=>a.length>cap||a.some(u=>!row[u]||row[v]||(u&v)!==v))||unmatched.some(u=>!row[u]))throw Error("bad pairing");
const got=[...I].reduce((a,u)=>a+row[u],0);
const lower=35+Math.ceil((35-unmatched.length)/cap);
if(got!==35||I.size!==lower)throw Error("not optimum");
return {I:[...I].sort((a,b)=>a-b),U:[...I].filter(i=>!row[i]).sort((a,b)=>a-b),row:Array.from(row),p:p[n],actualGap:p[n+1]-p[n],G,def,size:I.size,got,paid,paired:paid-unmatched.length,unmatched:unmatched.length,lower};
}

const inputs=[
 [4096,256,[11,14,19,22,41,69,97,112,137,138,193],4],
 [8192,512,[15,19,35,37,38,41,42,68,81,96,135,140,256],2]
];
const assert=x=>{if(!x)throw Error("shape pooling certificate");};
function pools({I,U}) {
 const bit=i=>1n<<BigInt(i);
 const sig=I.map(v=>U.reduce((z,u,i)=>z|(((u&v)===u)<<i),0));
 const K=[0n];
 for(let j=0;j<U.length;j++){
   const s=sig.reduce((x,c,i)=>x|((c&(1<<j))?bit(i):0n),0n);
   K.push(...K.map(k=>k^s));
 }
 const pc=x=>{let p=0;while(x){x&=x-1n;p++;}return p;};
 const sorted=K.slice(1).sort((a,b)=>pc(a)-pc(b)), minimal=[];
 for(const x of sorted)if(!minimal.some(y=>(x&y)===y))minimal.push(x);
 let packing=[];
 function extend(i,s,L){
  if(L.length>packing.length)packing=L.slice();
  for(;i<minimal.length;i++)if(!(minimal[i]&s))extend(i+1,s|minimal[i],[...L,minimal[i]]);
 }
 extend(0,0n,[]);
 let rank=0;const bases=[],ranks=[];
 const add=x=>{while(x){const i=(x&-x).toString(2).length-1;if(bases[i])x^=bases[i];else{bases[i]=x;rank++;return;}}};
 function go(i,k,acc,s){
   if(!k){if(!s)add(acc);return;}
   for(;i<=I.length-k;i++)go(i+1,k-1,acc|bit(i),s^sig[i]);
 }
 for(let k=1;k<=4;k++){go(0,k,0n,0);ranks.push(rank);}
 return [minimal.length,packing.length,I.length-packing.length,...ranks];
}
const A=inputs.map(t=>audit(...t));
assert(JSON.stringify(A.map(z=>[z.p,z.actualGap,z.size,z.paid,z.paired]))===
 "[[38891,12,40,135,119],[84047,6,47,273,261]]");
assert(JSON.stringify(A.map(pools))==="[[24,3,37,0,31,31,35],[1486,6,41,0,18,18,35]]");

const frame=(()=>{
const b=A[0].row;

function opt(a){
 const q=35,S=36,N=16;
 let A=new Int16Array((N+1)*S),B=new Int16Array(A.length),K=new Int16Array(A.length);
 for(let l=0;l<=N;l++)for(let k=1;k<=q;k++)A[l*S+k]=999;
 const dx=new Uint16Array(16),dy=new Uint16Array(16);
 for(let i=0;i<N;i++)for(let t=0;t<4;t++)if(i>>t&1){dx[i]|=1<<a[t];dy[i]|=1<<a[t+4];}
 for(let y=0;y<N;y++){
  for(let k=0;k<=q;k++)K[N*S+k]=A[N*S+k];
  for(let l=N-1;l>=0;l--)for(let k=0;k<=q;k++)K[l*S+k]=Math.min(A[l*S+k],K[(l+1)*S+k]);
  let c=0;
  for(let l=0;l<=N;l++){
   if(l)c+=b[dx[l-1]|dy[y]];
   for(let k=0;k<=q;k++)B[l*S+k]=l+K[l*S+Math.max(0,k-c)];
  }
  [A,B]=[B,A];
 }
 let min=999;for(let l=0;l<=N;l++)min=Math.min(min,A[l*S+q]);
 return min;
}
const a=[], used=new Uint8Array(8);let total=0,best=999,opts=[];
function go(){if(a.length===8){if(a[0]>a[4])return;total++;const z=opt(a);if(z<best){best=z;opts=[];}if(z===best)opts.push(a.slice());return;}for(let t=0;t<8;t++)if(!used[t]){used[t]=1;a.push(t);go();a.pop();used[t]=0;}}
go();return {best,opts,total,w:opt([1,7,2,3,4,6,0,5])};
})();
assert(frame.best===42&&frame.total===20160&&frame.opts.length===2);
```
