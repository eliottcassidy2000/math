# Flat-row-84 cap-18 horizon improves to depth 828

The [shared-offset phase search](euler_gilbreath_flat84_coupled_offsets_depth848_20261212.md) remains manageable after regenerating all 73# components longer than 830 sites. It rejects every candidate at 831 selected sites. Therefore depth **828** is a new upper bound for this branch of the cap-18 residue problem.

The lower discard threshold gives 4,680 component representatives; the largest still has 896 sites. A fast exact initial common-subsequence test encodes which positions first attain each positive DP level as bits in S. With mask M for the next symbol, updating those first positions is S <- X & ~(X-Y), where X=S|M and Y=(S<<1)|1. The subtraction borrows once for each prior level threshold until its first eligible position in X; the resulting selected positions are the new thresholds. This is just the usual LCS row update in bit form. The replay can alternatively bypass the bit prefilter and use the ordinary suffix table for every pair, without changing the decision. The stronger coupled greedy offset test and early recurrence reads are unchanged.

| Selected sites | Initial candidates | Search nodes | Maximum in one component | Passes |
| --- | --- | --- | --- | --- |
| 845 | 197 | 232839 | 3549 | 0 |
| 840 | 262 | 427980 | 6921 | 0 |
| 831 | 925 | 1606243 | 22067 | 0 |

All guards completed. A genuine longer cap-18 selected tape would contain a contiguous 831-rank subword obeying the same Δ^85 recurrence in a retained component. This is a negative residue-model certificate, not a prime-run claim.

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
 if(row.length&&v-row.at(-1)>18){if(row.length>830)D.push(row);row=[];}
 row.push(v);
}
if(row.length>830)D.push(row);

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
    if(count>830){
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

if(D.length!==4680)throw Error('wheel-lift');
const taps=[];for(let u=0;u<85;u++)if((u&85)===u)taps.push(85-u);
function prep(a){const A=a.length,F=new Uint16Array((A+1)*2).fill(A+1);for(let i=A-1;i>=0;i--){F[2*i]=F[2*(i+1)];F[2*i+1]=F[2*(i+1)+1];F[2*i+a[i]]=i+1;}return F;}
function table(a,b){const m=b.length+1, v=new Uint8Array((a.length+1)*m);for(let i=a.length-1;i>=0;i--)for(let j=b.length-1;j>=0;j--)v[i*m+j]=a[i]===b[j]?1+v[(i+1)*m+j+1]:Math.max(v[i*m+j+1],v[(i+1)*m+j]);return v;}

const fm=Array.from({length:85},(_,i)=>1n<<BigInt(i));
for(let i=85;i<128;i++)fm.push(taps.reduce((a,t)=>a^fm[i-t],0n));
const known=fm.map(x=>x.toString(2).length), fv=fm.map((x,i)=>i<85?null:Array.from({length:85},(_,j)=>j).filter(j=>x>>BigInt(j)&1n));
function lcs(a,b){
 let A=[0n,0n],S=0n;for(let j=0;j<b.length;j++)A[b[j]]|=1n<<BigInt(j);
 for(const x of a){const p=A[x]|S, y=(S<<1n)|1n; S=p&~(p-y);}
 let z=0;while(S){S&=S-1n;z++;}return z;
}
function check(a,n,quota=100000000){
 const E=a.length-n,J=Math.ceil(n/128),rows=[],lengths=[];
 for(let i=0;i<J;i++){const z=Math.min(128,n-128*i);lengths.push(z);rows.push(a.slice(128*i,128*i+z+E));}
 for(let i=0;i<J;i++)for(let j=0;j<i;j++)if(lcs(rows[i],rows[j])<lengths[i])return [false,0];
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

for(const [n,C,W,M] of [[845,197,232839,3549],[840,262,427980,6921],[831,925,1606243,22067]]){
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
