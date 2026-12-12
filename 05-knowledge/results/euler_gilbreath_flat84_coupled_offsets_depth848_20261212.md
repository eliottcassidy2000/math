# Joint rank offsets lower the flat-row-84 horizon to depth 848

[The 73# flat-row-84 check](gauss_gilbreath_flat84_joint_coded_phase_depth853_20261212.md) rejects 856 selected sites by giving every window the same Δ^85 phase. Keeping the positions in **one globally ordered selection** rather than seven overlapping windows strengthens the necessary test. It rejects 851 selected sites, so the depth is at most **848** in the cap-18 residue model. The positive-prime occurrence problem is separate.

## The missing gluing variable is a shared skip count

In a wheel component of L sites, searching n selected ranks leaves E=L-n skips. At rank i the selected index lies between i and i+E. For each 128-block of the selected tape, keep the common phase prefix, but let the start of the next block inherit the actual earliest finish of the preceding block, including its as-yet-unassigned selected slots. Every unspecified slot can be filled by the very next site. At a specified bit, take the earliest next site of that bit. This greedy scan is exact for the currently specified ranks: induction shows its selected site at each rank is no later than the site in any embedding. In particular exceeding E skips eliminates every completion of that phase prefix. It also prevents the same physical site from paying for two windows.

For speed, a cached local table maps a starting offset to the earliest finish of the current common prefix in each block. Compose those maps from left to right, adding the wildcard slots. The cache is cleared at the newly branched prefix length; older prefixes are unchanged. This is the same global greedy scan, not a second relaxation.

The code also consumes **already determined nonconsecutive slots before the first 85 bits have been fully assigned**. Represent each forced phase position as a binary linear form in the 85 free initial bits. Position 96, for example, depends only on the first 65. At each prefix read every tail bit whose linear form is already determined; leave all others wildcard. Once 85 bits are fixed the full seven-block tape is fixed, so the final scan verifies actual increasing positions. The cap-18 condition is only used to restrict the wheel components; ignoring gaps between selected sites inside a component can only enlarge the search. The original independent-window LCS test remains as a cheap necessary prune.

## Exact result and replay

Keep the 1,548 component representatives and the preprocessing from the linked proof. At n=856 the joint search needs 47,109 nodes instead of 70,909,281, with zero survivors. At n=851 there are 153 initial candidates, 108,327 total nodes and at most 2,177 in any component, no survivors and no guard stops. A genuine longer selected tape would contain an 851-rank contiguous selected subword still satisfying the recurrence. The supplied script regenerates the complete wheel and runs both cases.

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
 D=next;prod*=pp;if(!D.length)break;
}

if(D.length!==1548)throw Error('wheel-lift');
const taps=[];for(let u=0;u<85;u++)if((u&85)===u)taps.push(85-u);
function prep(a){const A=a.length,F=new Uint16Array((A+1)*2).fill(A+1);for(let i=A-1;i>=0;i--){F[2*i]=F[2*(i+1)];F[2*i+1]=F[2*(i+1)+1];F[2*i+a[i]]=i+1;}return F;}
function table(a,b){const m=b.length+1, v=new Uint8Array((a.length+1)*m);for(let i=a.length-1;i>=0;i--)for(let j=b.length-1;j>=0;j--)v[i*m+j]=a[i]===b[j]?1+v[(i+1)*m+j+1]:Math.max(v[i*m+j+1],v[(i+1)*m+j]);return v;}

const fm=Array.from({length:85},(_,i)=>1n<<BigInt(i));
for(let i=85;i<128;i++)fm.push(taps.reduce((a,t)=>a^fm[i-t],0n));
const known=fm.map(x=>x.toString(2).length), fv=fm.map((x,i)=>i<85?null:Array.from({length:85},(_,j)=>j).filter(j=>x>>BigInt(j)&1n));
function check(a,n,quota=100000000){
 const E=a.length-n,J=Math.ceil(n/128),rows=[],lengths=[];
 for(let i=0;i<J;i++){const z=Math.min(128,n-128*i);lengths.push(z);rows.push(a.slice(128*i,128*i+z+E));}
 const F=rows.map(prep),T=[];
 for(let i=0;i<J;i++)for(let j=0;j<i;j++)T.push([i,j,table(rows[i],rows[j]),lengths[i],rows[j].length+1]);
 if(T.some(([i,j,t,l])=>t[0]<l))return [false,0];
 T.sort((a,b)=>a[2][0]-b[2][0]);
 const buf=new Uint8Array(128),glob=prep(a),C=Array.from({length:129},()=>new Int32Array(J*(E+1)).fill(-1));
 let nodes=0,w=null,guard=false,pr=0;
 function mat(p,j,x){
  if(!p)return x;
  const idx=j*(E+1)+x;
  if(C[p][idx]>=0)return C[p][idx];
  const y=mat(p-1,j,x);
  return C[p][idx]=y>lengths[j]+E?y:F[j][2*y+buf[p-1]];
 }
 function global(p,tail){
  if(tail)for(let i=85;i<128;i++)if(known[i]<=p){let b=0;for(const j of fv[i])b^=buf[j];buf[i]=b;}
  let x=0;
  for(let j=0;j<J;j++){
   const h=Math.min(p,lengths[j]);
   x=mat(h,j,x)-h;if(x>E)return false;
   if(tail) {
    let k=128*j+h+x; 
    for(let i=h;i<lengths[j];i++){
      k=known[i]<=p?glob[2*k+buf[i]]:k+1;
      if(k>128*j+i+1+E)return false;
    }
    x=k-128*j-lengths[j];
   }
  }
  return true;
 }
 function dfs(p,X){
  if(++nodes>quota){guard=true;return false;}
  for(const [i,j,t,l,m] of T)if(p<l&&t[X[i]*m+X[j]]<l-p)return false;
  if(p>=8&&!global(p,p>=64)){pr++;return false;}
  if(p===85){w=Array.from(buf).join('');return true;}
  for(let b=0;b<=1;b++){
   const Y=X.map((i,j)=>p>=lengths[j]?i:F[j][2*i+b]);
   if(Y.some(x=>x>p+1+E))continue;
   buf[p]=b;C[p+1].fill(-1);if(dfs(p+1,Y))return true;if(guard)return false;
  }return false;
 }
 const out=dfs(0,Array(J).fill(0));return [out?true:guard?null:false,nodes,w,pr];
}

for(const [n,C,W,M] of [[856,117,47109,1069],[851,153,108327,2177]]){
 let candidates=0,work=0,max=0;
 for(const {base,off} of D){if(off.length<n)continue;
  const a=off.map(x=>(Number(base%4n)+x)>>1&1),r=check(a,n);
  if(r[0]!==false)throw Error(JSON.stringify([n,String(base),r]));
  if(r[1])candidates++;
  work+=r[1];max=Math.max(max,r[1]);
 }
 if(candidates!==C||work!==W||max!==M)throw Error([n,candidates,work,max]);
 console.log({n,candidates,work,max});
}
```
