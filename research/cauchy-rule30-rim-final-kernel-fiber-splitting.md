# The eighth and ninth rim kernels split into copies of the same 43-dimensional code

The [ninth unrestricted even-block packet](https://github.com/eliottcassidy2000/math/blob/e893139f794708138e0fe5deda0d390a1d6af1ff/research/cauchy-rule30-ninth-rim-kernel-347-bits.md) has a pure top-register kernel of rank 172. There is an exact structural reason for the observed factors at widths 7,8,9, witnessed by binary row reduction. Let W_k be the space of pure kth-register toggle functions on the k−1 lower bits. On fixing the **earliest k−7 lower bits**, restrict a toggle function to the remaining six bits. Each of these restrictions has exactly the same image code W_7, with the same coordinate order. Moreover these fibers are independent.

| width k | number of six-bit fibers | rank per fiber | exact joint rank |
|---:|---:|---:|---:|
| 7 | 1 | 43 | 43 |
| 8 | 2 | 43 | 86 |
| 9 | 4 | 43 | 172 |

This means that every choice of four admissible seven-register toggle tables can be glued into one pure ninth-register action, and no other tables can occur on the fibers. It is stronger than the identity 172=4·43. It proves the split through width nine only, not an asymptotic rate or a claim about reachable rim data on the single-impulse orbit.

## Proof certificate

Use the lifted quotient-and-kernel sift from the ninth packet proof. For each generated binary basis vector, read its restriction at indices f+2^(k−7)x with f fixed, 0≤x<64. Row-reduce these 64-bit vectors in declared coordinate order. The replay checks equality of the **entire reduced basis**, not merely equality of dimensions. The coordinate map from a full toggle table to all its restrictions is always injective because the fibers partition the states. With each image equal to W_7 and the joint rank equal to the sum of the ranks, the image is the full product. No gluing assumption goes into the computation.

The [mod-four checksum](https://github.com/eliottcassidy2000/math/blob/bdfd69828130fe7b250d0835b74c214160fcf38b/research/cauchy-rule30-rim-packet-length-mod-four-checksum.md) bounds the corresponding local six-input space by 44, so exactly one additional dimension is missing in every checked fiber. The [marked wheel cross](https://github.com/eliottcassidy2000/math/blob/95565637387310c429eb04b062455163d3b21d4f/research/nemenyi-gilbreath-five-fence-phase-cross-at-cap-163.md) provides the opposite example: its marginal coordinate counts do not multiply. This packet happens to be a product, and a joint rank check is what proves it.

```js
function run(k){
 const N=1<<k,M=N>>>1,J=M-1,id=Uint16Array.from({length:N},(_,i)=>i);
 const comp=(a,b)=>{const c=new Uint16Array(N);for(let x=0;x<N;x++)c[x]=a[b[x]];return c;};
 const inv=a=>{const b=new Uint16Array(N);for(let x=0;x<N;x++)b[a[x]]=x;return b;};
 function letter(r){return Uint16Array.from(id,x=>{let y=x;const B=j=>j===0?1:j===-1?0:x>>(j-1)&1;for(let j=1;j<=k;j++){
 const u=B(j-1),v=B(j-2);y^=((u*(1^(r>>(j-1)&1)))^(v*(1^(r>>j&1)))^(u*v))<<(j-1);}return y;});}
 const G=[],g=letter(0),letters=Array.from({length:1<<(k+1)},(_,i)=>letter(i));const original=letters.flatMap(a=>[comp(a,g),comp(g,a)]);
 const basis=Array(M),list=[];
 function addVector(v){for(let j=0;j<M;j++)if((v[j>>>5]>>>(j&31))&1){
   if(!basis[j]){basis[j]=v;list.push(v);return;}
   for(let i=j>>>5;i<v.length;i++)v[i]^=basis[j][i];
 }}
 function addPure(p){const v=new Uint32Array(Math.ceil(M/32));for(let i=0;i<M;i++){if((p[i]&J)!==i)throw Error("not pure");if(p[i]&M)v[i>>>5]^=1<<(i&31);}addVector(v);}
 function chains(){const T=[];for(let i=0;i<M;i++){const s=G.filter(x=>x.l>=i).map(x=>x.p),p=[],q=[],O=[i];p[i]=q[i]=id;
 for(let j=0;j<O.length;j++){const x=O[j];for(const u of s){const y=u[x]&J;if(!p[y]){O.push(y);p[y]=comp(u,p[x]);q[y]=inv(p[y]);}}}
 T.push({s,p,q,O});}return T;}
 let T=chains();
 function sift(p,start){for(let i=start;i<M;i++){const v=p[i]&J;if(v!==i){const q=T[i].q[v];if(!q)return {p,l:i};p=comp(q,p);}}addPure(p);return null;}
 for(const p of original){const fail=sift(p,0);if(fail){G.push(fail);T=chains();}}
 check:while(true){for(let i=0;i<M;i++){const {s,p,q,O}=T[i];
 for(const x of O)for(const a of s){const y=a[x]&J,b=q[y],z=p[x];let same=true;for(let j=0;j<N;j++)if(b[a[z[j]]]!==j){same=false;break;}if(same)continue;
 const h=comp(b,comp(a,z));const fail=sift(h,i+1);if(fail){G.push(fail);T=chains();continue check;}}}break;}
 for(let j=0;j<list.length;j++)for(const {p} of G){let v=new Uint32Array(Math.ceil(M/32)),u=list[j];for(let i=0;i<M;i++)if((u[i>>>5]>>>(i&31))&1){const y=p[i]&J;v[y>>>5]^=1<<(y&31);}addVector(v);}
 const sizes={};let log2=0;for(const {O} of T){if(O.length>1)sizes[O.length]=(sizes[O.length]??0)+1;log2+=Math.log2(O.length);}
 const fibers=[];const R=1<<(k-7);let codes=[];
for(let f=0;f<R;f++){const rows=[];let rank=0;for(const a of list){let v=0n;for(let x=0;x<64;x++){const y=f+x*R;if((a[y>>>5]>>>(y&31))&1)v^=1n<<BigInt(x);}for(let x=0;x<64;x++)if((v>>BigInt(x))&1n){if(!rows[x]){rows[x]=v;rank++;break;}v^=rows[x];}}for(let x=63;x>=0;x--)if(rows[x])for(let j=0;j<x;j++)if(rows[j]&&((rows[j]>>BigInt(x))&1n))rows[j]^=rows[x];fibers.push(rank);codes.push(rows.map(v=>v.toString(16)).join(","));}
return {k,quotient:log2,kernel:list.length,total:log2+list.length,sizes,fibers,codes};
}
let base;
for(const k of [7,8,9]){
 const r=run(k), count=1<<(k-7);
 if(k===7)base=r.codes[0];
 if(r.kernel!==43*count||r.codes.length!==count||
    r.fibers.some(v=>v!==43)||r.codes.some(v=>v!==base))throw Error(JSON.stringify(r));
}
```
