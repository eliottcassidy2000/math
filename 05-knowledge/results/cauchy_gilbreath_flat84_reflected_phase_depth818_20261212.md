# Reflection-folded flat-row-84 check: depth at most 818

The cap-18 residue model with flat row 84 has no word on **821 selected sites**, so the height-six horizon after the [row-85 ancestry cutoff](https://github.com/eliottcassidy2000/math/commit/4c16a56d7face2f1bc3147752e723b7474cc3630) drops from [Euler's depth 828](https://github.com/eliottcassidy2000/math/commit/29c07afe91a49ec43bdc12c558e37b8ad017cdfd) to **depth 818**. This leaves depths **168–818** in that later branch; it neither proves a height-six example in the remaining interval nor resolves Gilbreath.

## Fold the wheel by reflection, not by dropping a child

Use the [cap-18 components of the 73# wheel](cauchy_gilbreath_cap18_global_wheel_horizon_20261212.md). In the prime-by-prime lift keep every component of at least 810 sites, up to reflection; short components cannot grow. Reflection on residues negates the coordinates, reversing the site order. It preserves the gap bound. On odd integers it complements the bit (p−1)/2 modulo two as well as reversing the order, up to another global complement from translation by the primorial. Reversal preserves the Δ^85 recurrence by symmetry of its binomial coefficients, and complementation preserves it because Δ annihilates constants.

After keeping one orientation of a parent, lift it in **all** p residue phases. Split each filtered child and then normalize it by reflecting it to the smaller of its two possible left endpoints modulo pW. Do not just discard a noncanonical child: its reflected parent may not have been grown. To justify completeness, any hypothetical child has an old parent. If that old parent was not kept, reflect the hypothetical child first; it then occurs in a phase of the retained parent. Converting generated children to their canonical forms and deduplicating identical left endpoints therefore preserves every orbit.

## Test one shared coded phase

The remaining test is [Euler's coupled-offset search](https://github.com/eliottcassidy2000/math/commit/703f3949315bf64dd4928789cbe9d45858e7b110). The old [pairwise LCS gate](cauchy_gilbreath_cap18_flat_row84_phase_wheel_horizon_20261212.md) runs first with a binary bitset. The phase search then composes earliest-finish maps in actual rank order, using every known linear recurrence bit. With no valid monotone embedding for a partial phase, none of its completions can work. When a whole phase is found, a further optional DP checks physical gaps: at rank i and offset j, predecessors are exactly the previous offsets in [max(0,lower(i+j)−i+1),j], where lower finds the first site within 18 of the current site. A sliding count gives an exact existence check in O(n(e+1)), where e is the deletion budget. It rejects, for example, the pattern 00 in a 010 area at offsets 0,14,28 although the unconstrained subsequence accepts. At this cutoff no phase reaches that final test, so the negative result already holds in the stronger sense of excluding even uncapped embeddings *inside* the components.

The replay retains **9,587** folded component representatives above 809 sites. At target 821, **4,848** are size-eligible, **752** pass the initial LCS gate, and the coded search takes **4,600,182 nodes**, with **129,391** the maximum for a representative. There are no surviving phases and no stopped guards. Longer candidate words would have a contiguous selected subword of length 821, inheriting the local recurrence and the gap constraints.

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
 if(row.length&&v-row.at(-1)>18){if(row.length>809)D.push(row);row=[];}
 row.push(v);
}
if(row.length>809)D.push(row);

D=D.map(row=>({base:BigInt(row[0]),off:row.map(v=>v-row[0])}));let prod=BigInt(W); const canonical=(b,e,w)=>((b%w+w)%w)<=(((-e)%w+w)%w);
D=D.filter(({base,off})=>canonical(base,base+BigInt(off.at(-1)),prod));
for(const p of [23,29,31,37,41,43,47,53,59,61,67,71,73]){
 const next=[],seen=new Set();let max=0,where;
 const pp=BigInt(p),w=Number(prod%pp);
 for(const {base,off} of D){
  const bm=Number(base%pp);
  for(let j=0;j<p;j++){
   const delta=(bm+j*w)%p;let start=0,prev=-1,count=0;
   const flush=i=>{
    if(count>max){max=count;where=(base+BigInt(j)*prod+BigInt(off[start])).toString();}
    if(count>809){
     const B=[],u=off[start];for(let k=start;k<i;k++)if((off[k]+delta)%p)B.push(off[k]-u);
     let c=base+BigInt(j)*prod+BigInt(u);const len=B.at(-1),w2=prod*pp;
     if(!canonical(c,c+BigInt(len),w2)){c=-c-BigInt(len);B.reverse();for(let l=0;l<B.length;l++)B[l]=len-B[l];}
     c=(c%w2+w2)%w2;const k=c.toString();
     if(!seen.has(k)){seen.add(k);next.push({base:c,off:B});}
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


const taps=[];for(let u=0;u<85;u++)if((u&85)===u)taps.push(85-u);
function prep(a){const A=a.length,F=new Uint16Array((A+1)*2).fill(A+1);for(let i=A-1;i>=0;i--){F[2*i]=F[2*(i+1)];F[2*i+1]=F[2*(i+1)+1];F[2*i+a[i]]=i+1;}return F;}
function table(a,b){const m=b.length+1, v=new Uint8Array((a.length+1)*m);for(let i=a.length-1;i>=0;i--)for(let j=b.length-1;j>=0;j--)v[i*m+j]=a[i]===b[j]?1+v[(i+1)*m+j+1]:Math.max(v[i*m+j+1],v[(i+1)*m+j]);return v;}

const fm=Array.from({length:85},(_,i)=>1n<<BigInt(i));
for(let i=85;i<128;i++)fm.push(taps.reduce((a,t)=>a^fm[i-t],0n));
const known=fm.map(x=>x.toString(2).length), fv=fm.map((x,i)=>i<85?null:Array.from({length:85},(_,j)=>j).filter(j=>x>>BigInt(j)&1n));
let leaves=0,physicalKills=0;
function fast(a,b){
 let A=0n,B=0n,r=0n;for(let j=0;j<b.length;j++){const h=1n<<BigInt(j);if(b[j])B|=h;else A|=h;}
 for(const z of a){const x=(z?B:A)|r;r=x&~(x-((r<<1n)|1n));}
 let k=0;for(;r;r&=r-1n)k++;return k;
}
function capFit(a,off,n,phase,at){
 const E=a.length-n,lo=new Uint16Array(a.length);
 for(let i=1,j=0;i<a.length;i++){while(off[i]-off[j]>18)j++;lo[i]=j;}
 let prev=new Uint8Array(E+1),cur=prev.slice();
 const match=(rank,val)=>known[rank%128]>at||val===phase[rank%128];
 for(let j=0;j<=E;j++)prev[j]=match(0,a[j]);
 for(let i=1;i<n;i++){
  let sum=0,first=0,any=false;
  for(let j=0;j<=E;j++){
   sum+=prev[j];const y=i+j,l=Math.max(0,lo[y]-i+1);while(first<l)sum-=prev[first++];
   cur[j]=!!sum&&match(i,a[y]);any=any||cur[j];
  }
  if(!any)return false;[prev,cur]=[cur,prev];
 }
 return prev.some(Boolean);
}
function check(a,n,quota=100000000,off=null){
 const E=a.length-n,J=Math.ceil(n/128),rows=[],lengths=[];
 for(let i=0;i<J;i++){const z=Math.min(128,n-128*i);lengths.push(z);rows.push(a.slice(128*i,128*i+z+E));}
 for(let i=0;i<J;i++)for(let j=0;j<i;j++)if(fast(rows[i],rows[j])<lengths[i])return [false,0];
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
  if(p===85)leaves++;
  if(off&&p===85&&!capFit(a,off,n,buf,p)){physicalKills++;return false;}
  if(p===85){w=Array.from(buf).join('');return true;}
  for(let b=0;b<=1;b++){
   const Y=X.map((i,j)=>p>=lengths[j]?i:F[j][2*i+b]);
   if(Y.some(x=>x>p+1+E))continue;
   buf[p]=b;C[p+1].fill(-1);if(dfs(p+1,Y))return true;if(guard)return false;
  }return false;
 }
 const out=dfs(0,Array(J).fill(0));return [out?true:guard?null:false,nodes,w,pr];
}


console.log({wheel:D.length});if(D.length!==9587)throw Error("wheel count");
for(const n of [821]){
 let candidates=0,work=0,max=0,survivors=[],processed=0;
 leaves=0;physicalKills=0;
 for(const {base,off} of D){if(off.length<n)continue;
  const a=off.map(x=>(Number(base%4n)+x)>>1&1),r=check(a,n,1000000,off);
  if(r[0]!==false)survivors.push([String(base),off.length,r[0],r[1],r[2]]);
  if(r[1])candidates++;work+=r[1];max=Math.max(max,r[1]);processed++;
  if(n===821&&processed%1000===0)console.log({n,processed,candidates,work,leaves,physicalKills,survivors:survivors.length});
 }
 console.log({n,candidates,work,max,survivors:survivors.slice(0,5),survivorCount:survivors.length,processed,leaves,physicalKills});
 if(survivors.length||processed!==4848||candidates!==752||work!==4600182||max!==129391||leaves!==0)throw Error("phase audit");
}
```
