# One named gap predicts the only depth-87 delay in the large-excursion family

In the [mod-3-and-5 arbitrary large-excursion certificate](https://github.com/eliottcassidy2000/math/blob/03dea55f90d604a511aefd285e734b8b1b4ffbaf/research/gauss-gilbreath-row110-arbitrary-large-primitive-excursion-composition.md), every primitive excursion has at least four edited gaps, and all compatible tapes agree at row 87. The global row-87 deadline is exactly the cost of **one** named four-gap change.

The catalog splits into 759 independent components after padding the edit intervals by 87. Exactly one component can last past depth 84. It has eight compatible choices: any subset of three four-edit excursions starting at zero-based raw indices 141843, 141883 and 141903. The four choices with the middle excursion all die at depth 87. The four without it die at depths 0, 6 or 26. All other components die by depth 84 even when several local excursions are selected jointly.

Any of the middle four raw positions therefore decides whether the whole tape has joined the reference by 84. The first one, index **141883**, has observed half-gap 3 and its band alternative 5. A single exact read of 3 certifies the *entire row 84* across the remaining product of compatible choices in this family. If it reads 5, row 86 still differs and row 87 is the first matching row. Without any such reading, some compatible tapes fail to coalesce by 86. Under the uniform combinatorial model, exactly half of all choices coalesce by 84, 85 or 86, because four of the eight choices in that one component remain. This is not a probability law for primes.

The finite replay uses exactly the same joint component proof and retains the extinction depth for each local choice. It does not assume isolated changes commute. This uses only the stated excursion promise and the mod-3-and-5 selection, not a general one-query seed certificate for all competitors.

```js


const N=262144,D=110,F=new Uint8Array(4000001),p=[];
for(let v=2;v<F.length&&p.length<N+2;v++)if(!F[v]){p.push(v);for(let z=v*v;z<F.length;z+=v)F[z]=1;}
const R=[Uint8Array.from({length:N},(_,i)=>(p[i+2]-p[i+1])/2)];
for(let t=1;t<=D;t++){let a=R[t-1];R.push(Uint8Array.from({length:a.length-1},(_,i)=>Math.abs(a[i]-a[i+1])));}

const delta=x=>x<3?0:((Math.floor((x-3)/2)&1)?-2:2),d=Int8Array.from(R[0],delta);

const Q=[3,5];let active=[],maxActive=0,maxShift=0,maxSpan=0,closed=0;
const counts={},pieces=[];
function allowed(i,H){const v=p[i+2]+4*H;return Q.every(q=>v===q||v%q);}
for(let i=0;i<N;i++){
 const next=[],s=d[i]/2;
 for(const {H,edits} of active){
  if(allowed(i,H))next.push({H,edits});
  if(s){
   const k=H+s;
   if(k&&allowed(i,k))next.push({H:k,edits});
   if(k&&allowed(i,k))next.at(-1).edits=[...edits,i];
   if(!k){
    const n=edits.length+1;counts[n]=(counts[n]??0)+1;maxSpan=Math.max(maxSpan,i-edits[0]);closed++;
    if(n>=4)pieces.push([...edits,i]);
   }
  }
 }
 if(s&&allowed(i,s))next.push({H:s,edits:[i]});
 active=next;maxActive=Math.max(maxActive,active.length);for(const r of active)maxShift=Math.max(maxShift,Math.abs(r.H));
 if(active.length>200000)throw Error("too many");
}


const R0=R[0];for(let t=111;t<=112;t++){const A=R.at(-1);R.push(A.slice(1).map((v,i)=>Math.abs(v-A[i])))}
function replay(edits,T=112, trace=false){
 let a=edits[0],b=edits.at(-1),v=Int16Array.from(R0.subarray(a,b+1));for(const j of edits)v[j-a]+=d[j];
 let path=[],wall=0,seed=0,binary=0;
 for(let t=0;t<=T;t++){
 if(trace){let xx=[];for(let z=a;z<=b;z++)if(v[z-a]!==R[t][z])xx.push(z);path.push(xx);}
 if(!a&&v[0]>1)wall++;
 if(t===110)for(let z=a;z<=b;z++)if(v[z-a]!==R[t][z])seed++;
 if(t===112)for(let z=a;z<=b;z++)if(v[z-a]>1)binary++;
 if(t===T)break;
 let L=Math.max(0,a-1),U=Math.min(b,N-t-2),A=R[t],B=R[t+1],l=U+1,r=L-1,w=new Int16Array(U-L+1);
 for(let z=L;z<=U;z++){const x=z>=a?v[z-a]:A[z],y=z+1<=b?v[z+1-a]:A[z+1];const val=w[z-L]=Math.abs(x-y);if(val!==B[z]){l=Math.min(l,z);r=z;}}
 if(r<l)return {death:t+1,path,wall,seed,binary};
 a=l;b=r;v=w.subarray(l-L,r-L+1);
 }
 return {death:T+1,path,wall,seed,binary};
}
pieces.sort((a,b)=>a[0]-b[0]);let P=pieces.map(x=>({x,a:x[0],b:x.at(-1)}));

let clusters=[],B=[],last=-1;
for(const x of P){if(x.a>last+87&&B.length){clusters.push(B);B=[];}B.push(x);last=B.length===1?x.b:Math.max(last,x.b);}if(B.length)clusters.push(B);

let mult={},maxGlobal=0;let total=1n, hist={}, worst=0, witness=null,bad=[],height=0, maxSelected=0;
let profiles=[],mean=0,variance=0,top=1n;
for(const C of clusters){let records=[{ed:[],death:0}];let ct=[1],dead=new Int32Array(88);dead[0]=1;
 let num=1,kmax=0;
 function run(from,prev,ed,k){
 for(let j=from;j<C.length;j++){const x=C[j];if(x.a<=prev)continue;
 let z=ed.concat(x.x),v=replay(z,87);num++;ct[k]=(ct[k]??0)+1;dead[v.death]++;records.push({ed:z,death:v.death});kmax=Math.max(kmax,k);hist[k]=(hist[k]??0)+1;maxSelected=Math.max(maxSelected,k);
 if(v.death>worst){worst=v.death;witness=z;}
 if(v.wall||v.death>87)bad.push(z);
 run(j+1,x.b,z,k+1);
 }
 }
 run(0,-1,[],1);profiles.push({ct,dead:[...dead],num,records});let m=ct.reduce((s,v,i)=>s+i*v,0)/num;mean+=m;variance+=ct.reduce((s,v,i)=>s+i*i*v,0)/num-m*m;top*=BigInt(ct.at(-1));total*=BigInt(num);maxGlobal+=kmax;mult[num]=(mult[num]??0)+1;
}
if(p.at(-1)!==3681151 || R.some(a=>a[0]>1) || R[112].some(v=>v>1) ||
   pieces.length!==2279 || clusters.length!==759 || bad.length || worst!==87 ||
   maxGlobal!==1149 || Object.values(hist).join()!=="2279,2488,1286,519,170,19")
  throw Error("certificate failed");

const list=profiles.filter(o=>o.dead[87]);if(list.length!==1)throw Error("cluster");
const {records}=list[0],supp=[...new Set(records.flatMap(r=>r.ed))].sort((a,b)=>a-b);
const guards=supp.filter(j=>records.filter(r=>r.death===87).every(r=>r.ed.includes(j)));
const at86=profiles.filter(o=>o.dead[86]).map(o=>o.dead[86]);
const maxima=profiles.map(q=>Math.max(...q.records.map(r=>r.death)));
const other=Math.max(...profiles.filter(x=>x!==list[0]).flatMap(x=>x.records.map(r=>r.death)));
if(guards.join()!=="141883,141884,141885,141886"||records.length!==8||records.filter(r=>r.death===87).length!==4||other!==84)throw Error({guards,other});
console.log({records,guards,other});
```
