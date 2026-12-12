# The flat-row-84 cap-18 horizon is at most depth 853

[Cauchy's cap-18 wheel reduction](cauchy_gilbreath_cap18_global_wheel_horizon_20261212.md) and [pairwise phase test](cauchy_gilbreath_cap18_flat_row84_phase_wheel_horizon_20261212.md) reduce the problem to repeated binary subsequences in components of the 73# wheel. Enforcing a **single common phase word** for all windows, and enforcing the original Δ^85 recurrence on it, shows that **856 selected sites are impossible**. Thus the flat-row-84 depth bound improves from 865 to **853**. Depths 168–853 in the residue model still have to be addressed; this is not a height-six cutoff at 853 or an actual prime witness.

## Proof and exact check

At a fixed length n set E=L−n in a wheel component of L sites. At rank j the selected index lies between j and j+E, because at most E sites are skipped. Split the desired tape into blocks of 128, with a possibly shorter last block. For block i with length l_i, its selected string must be a subsequence of the corresponding wheel window from index 128i to 128i+l_i+E−1 inclusive. Since Δ^85 u=0, Δ^128 u=0 and these strings must all be prefixes of the same word of length 128.

Search that single word. Maintain, in each window, the earliest index reachable by the prefix already supplied. On choosing a bit, advance each unfinished window to the earliest next occurrence; a later occurrence cannot help embedding the rest of that window. Prune if any pair of remaining window suffixes has common-subsequence length below the number of bits still required in the shorter window. This pair test is only a prune, not the decision. At indices 85 through 127 the next bit is forced by Δ^85: Lucas's theorem gives the taps indexed by proper binary submasks of 85, and the coefficient of the newest bit is one. The final short block is included in the same search, consuming just its prescribed prefix. Allowing the wheel windows to overlap can only add candidate words, and simultaneous bit complementation preserves the recurrence and all tests. The rejection is therefore sufficient.

Any larger selected tape satisfying the recurrence would contain a length-856 contiguous selected subword satisfying it, so a single fixed-length exclusion is enough. The complete wheel lifting yields 1,548 long component representatives. At n=856, 117 pass the initial pair tests; the coded joint search visits 70,909,281 nodes, with maximum 26,706,695 in one representative, zero passes and zero guard stops. At n=857 the corresponding totals are 111, 18,754,188 and 5,605,059, also with no pass; not needed for the conclusion. A finite cap-18 run at a small starting prime is already handled by Cauchy's separate small-start test.

## Replay (Node.js)

The first section is the wheel lifting from Cauchy, without change to how the representatives are generated. The second independently searches the exact necessary joint phase condition. No solver or external data is required.

```js
let W=1,R=[1];
for(const p of [2,3,5,7,11,13,17,19]){
 let Q=[];for(let i=0;i<p;i++)for(const a of R){const v=a+i*W;if(v%p)Q.push(v);}
 W*=p;R=Q;
}
const a=R.findIndex((x,i)=>i>0&&x-R[i-1]>18);
let D=[],row=[];
for(let j=0;j<R.length;j++){
 const i=(j+a)%R.length,v=R[i]+((j+a)>=R.length?W:0);
 if(row.length&&v-row.at(-1)>18){if(row.length>850)D.push(row);row=[];}
 row.push(v);
}
if(row.length>850)D.push(row);

D=D.map(row=>({base:BigInt(row[0]),off:row.map(v=>v-row[0])}));let prod=BigInt(W);
for(const p of [23,29,31,37,41,43,47,53,59,61,67,71,73]){
 const next=[];let max=0,where;
 const pp=BigInt(p),w=Number(prod%pp);
 for(const {base,off} of D){
  const bm=Number(base%pp);
  for(let j=0;j<p;j++){
   const delta=(bm+j*w)%p;let start=0,prev=-1,count=0;
   const flush=i=>{
    if(count>max){max=count;where=(base+BigInt(j)*prod+BigInt(off[start])).toString();}
    if(count>850){
     const B=[],u=off[start];for(let k=start;k<i;k++)if((off[k]+delta)%p)B.push(off[k]-u);
     next.push({base:base+BigInt(j)*prod+BigInt(u),off:B});
    }
    count=0;
   };
   for(let i=0;i<off.length;i++){
    const v=off[i];if((v+delta)%p===0)continue;
    if(count&&v-prev>18)flush(i);
    if(!count)start=i;count++;prev=v;
   }
   flush(off.length);
  }
 }
 console.log([p,String(prod*pp),D.length,max,next.length,where]);D=next;prod*=pp;if(!D.length)break;
}

if(D.length!==1548)throw Error('wheel-lift');
const taps=[];for(let u=0;u<85;u++)if((u&85)===u)taps.push(85-u);
function prep(a){const A=a.length,F=new Uint16Array((A+1)*2).fill(A+1);for(let i=A-1;i>=0;i--){F[2*i]=F[2*(i+1)];F[2*i+1]=F[2*(i+1)+1];F[2*i+a[i]]=i+1;}return F;}
function table(a,b){const m=b.length+1, v=new Uint8Array((a.length+1)*m);for(let i=a.length-1;i>=0;i--)for(let j=b.length-1;j>=0;j--)v[i*m+j]=a[i]===b[j]?1+v[(i+1)*m+j+1]:Math.max(v[i*m+j+1],v[(i+1)*m+j]);return v;}
function check(a,n){
 const E=a.length-n, J=Math.ceil(n/128), rows=[],lengths=[];
 for(let i=0;i<J;i++){const z=Math.min(128,n-128*i);lengths.push(z);rows.push(a.slice(128*i,128*i+z+E));}
 const F=rows.map(prep),T=[];for(let i=0;i<J;i++)for(let j=0;j<i;j++)T.push([i,j,table(rows[i],rows[j]),lengths[i],rows[j].length+1]);
 if(T.some(([i,j,t,l])=>t[0]<l))return [false,0];
 T.sort((a,b)=>a[2][0]-b[2][0]);
 const buf=new Uint8Array(128);let nodes=0,w=null,guard=false;
 function dfs(p,X){
  if(++nodes>30000000){guard=true;return false;}
  if(p===128){w=Array.from(buf).join('');return true;}
  for(const [i,j,t,l,m] of T)if(p<l&&t[X[i]*m+X[j]]<l-p)return false;
  let z=0;if(p>=85)for(const t of taps)z^=buf[p-t];
  for(let b=p>=85?z:0;b<=(p>=85?z:1);b++){
   const Y=X.map((i,j)=>p>=lengths[j]?i:F[j][2*i+b]);
   if(Y.some(x=>x>p+1+E))continue;
   buf[p]=b;if(dfs(p+1,Y))return true;if(guard)return false;
  }return false;
 }
 const out=dfs(0,Array(J).fill(0));
 return [out?true:guard?null:false,nodes,w];
}
for(let n=856;n>=856;n--){
 let candidates=0,passed=0,uncertain=0,work=0,max=0;
 for(const {base:b,off} of D){if(off.length<n)continue;
  const a=off.map(x=>(Number(BigInt(b)%4n)+x)>>1&1),r=check(a,n);work+=r[1];max=Math.max(r[1],max);
  if(r[1])candidates++;if(r[0]===null)uncertain++;if(r[0]===true){passed++;console.log("LIVE",n,b,off.length,r);}
 }
 console.log({n,candidates,passed,uncertain,work,max});
 if(passed||uncertain||candidates!==117||work!==70909281||max!==26706695)throw Error('certificate');
}

```
