const p=274177; function pow(a,n,p){let z=1;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z}
const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
const cols=new Uint32Array(2*p),bits=(k,i)=>cols[2*k+(i>>>5)]>>>(i%32)&1;
for(let i=0;i<64;i++){const n=i+8,a=pow(2,pow(2,n-1,128),p),C=pow(2,2*n+3,p),F=(a*a+1)%p;for(let k=0,x=(a+1)%p;k<p;k++){if(sq[(x*x%p-F+p)%p])cols[2*k+(i>>>5)]|=1<<(i%32);x+=C;if(x>=p)x-=p;}}

const X=new Uint32Array(p),Y=new Uint32Array(p),J=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026], K=new Set(J);
for(let k=0;k<p;k++){const a=cols[2*k],b=cols[2*k+1];X[k]=a^(a>>>14|b<<18);Y[k]=b^(b>>>14|a<<18);}
function assert(t){if(!t)throw Error("certificate");}
function order(A){return A.slice().sort((a,b)=>a-b);}
const s=1024, seed=[166862,175224],P=[seed];
for(let j=1;j<64;j++)P.push(P[j-1].map(k=>k*s%p));
assert(P[63].map(k=>k*s%p).join()===seed.join());
assert(new Set(P.flat()).size===128&&P.flat().every(k=>!K.has(k)));
const R=i=>order([...P[(i+64)%64],...P[(i+65)%64],...P[(i+66)%64]]);
const A=R(0),B=R(1),C=R(-1);assert(A.join()==="54417,65077,77129,117618,166862,175224");
for(let i=0;i<64;i++)for(let k=0;k<p;k++)if(i===0||i===17)assert(bits(k*s%p,i)===bits(k,(i+5)%64));

function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
const plus=new Uint8Array(p);for(let k=1;k<p;k++)plus[k]=pop(X[k])+pop(Y[k]);
const sorted=Array.from({length:p-1},(_,i)=>i+1).filter(k=>plus[k]<=38).sort((a,b)=>plus[a]-plus[b]||a-b);
const orbits=new Map(Array.from({length:64},(_,i)=>[R(i).join(),i])), found=new Set(),out=[];

assert(plus.slice(1).every(w=>w>=18&&w%2===0));

const L=sorted.filter(k=>plus[k]===18);
const parity=Uint8Array.from({length:p},(_,k)=>pop(X[k]&0x55555555)+pop(Y[k]&0x55555555));
const seen=new Uint8Array(p), reps=[];
for(const k of sorted)if(!seen[k]){
 let z=k;for(let t=0;t<64;t++){seen[z]=1;z=z*s%p;}if(plus[k]<=30&&plus[k]>=20)reps.push(k);
}
function single(k,limit){
 const A0=X[k],A1=Y[k],P0=Array.from(L),m=9,w=plus[k],h=parity[k],calls=Array(10).fill(0);
 const work=Array.from({length:9},()=>new Uint32Array(128));work[0].set(P0);
 const z=[];
 function go(len,d,a,b,c,x,y,z1,h0,h1,left1){
   calls[d]++;if(calls[d]>limit)return 0;
   const L=work[d],r=m-d;
   // The light pairs contribute (12,6) or (6,12) on the two critical cycles.
   const lo=Math.max(0,Math.ceil((h1+12*r-96)/6));
   const hi=Math.min(r,Math.floor((96-h0-6*r)/6));
   if(lo>hi||len<r)return 0;
   let n=0;for(let i=0;i<len;i++)if(parity[L[i]]===12)n++;
   if(n<lo||len-n<r-hi)return 0;
   for(let i=0;i<=len-r;i++){
     const v=L[i],p=parity[v],c0=X[v],c1=Y[v];
     if(h0+p>96||h1+18-p>96)continue;
     z[d]=v;if(r===1)return [k,...z];
     const U=c|(b&c0),V=z1|(y&c1),N=work[d+1];let l=0;
     for(let j=i+1;j<len;j++){const q=L[j];if(!(U&X[q])&&!(V&Y[q]))N[l++]=q;}
     if(l>=r-1){
       const Q=go(l,d+1,a|c0,b|(a&c0),U,x|c1,y|(x&c1),V,h0+p,h1+18-p,0);
       if(Q)return Q;
     }
   }
   return 0;
 }
 const ans=go(P0.length,0,A0,0,0,A1,0,0,h,w-h,0);
 return {k,w,h,ans,calls:calls.reduce((x,y)=>x+y,0),capped:calls.some(x=>x>limit)};
}

function enumerate9(k){
 const m=8,h=parity[k],A0=X[k],A1=Y[k],P0=L.filter(x=>x!==k), work=Array.from({length:8},()=>new Uint32Array(128));
 work[0].set(P0);
 const out=new Map(), z=[],calls=Array(9).fill(0);
 function dfs(len,d,a,b,c,x,y,z1,h0,h1){
   calls[d]++;
   const r=m-d;
   if(r===0){
      const key=c+":"+z1;
      if(!out.has(key))out.set(key,[c,z1,[k,...z],h0,h1]);return;
   }
   const lo=Math.max(0,Math.ceil((h1+12*r-96)/6)),hi=Math.min(r,Math.floor((96-h0-6*r)/6));
   if(lo>hi||len<r)return;
   const V=work[d];
   for(let i=0;i<=len-r;i++){
      const v=V[i],p=parity[v],c0=X[v],c1=Y[v];if(h0+p>96||h1+18-p>96)continue;
      const U=c|(b&c0),Z=z1|(y&c1);z[d]=v;
      let j0=0;
      if(r!==1){const N=work[d+1];for(let j=i+1;j<len;j++){const q=V[j];if(!(U&X[q])&&!(Z&Y[q]))N[j0++]=q;}if(j0<r-1)continue;}
      dfs(j0,d+1,a|c0,b|(a&c0),U,x|c1,y|(x&c1),Z,h0+p,h1+18-p);
   }
 }
 dfs(P0.length,0,A0,0,0,A1,0,0,h,18-h);
 return {out,calls};
}
const M0=Array.from({length:31},()=>[]);
for(let k=1;k<p;k++)if(plus[k]>=20&&plus[k]<=30)M0[plus[k]].push(k);
let witness, totals=[], types=new Map(), rotations=new Set();
for(const root of seed){
 const r=enumerate9(root);let hits=0,tried=0;
 for(const [x,y,Q,a,b] of r.out.values()){

    const R=[];let q=Q.slice();
    for(let i=0;i<64;i++){R.push(order(q).join());q=q.map(k=>k*s%p);}
    R.forEach(x=>rotations.add(x));R.sort();
    const id=R[0];if(!types.has(id))types.set(id,{bank:id.split(',').map(Number),orbit:new Set(R).size,left:a,right:b});

    for(let w=20;w<=30;w+=2){
      for(const k of M0[w]){
        tried++;if(!(x&X[k])&&!(y&Y[k])){
          hits++;witness=[...Q,k];break;
        }
      }
      if(witness)break;
    }
    if(witness)break;
 }
 totals.push({root,distinct:r.out.size,calls:r.calls,hits,tried});
 if(witness)break;
}

if(witness||totals.length!==2||totals.some(r=>r.distinct!==18||r.calls[8]!==18||r.hits))throw Error("extension census");
if(types.size!==4||rotations.size!==256||
   [...types.values()].some(r=>r.orbit!==64||[r.left,r.right].sort((a,b)=>a-b).join()!=="78,84")||
   Array.from(rotations).some(v=>v.split(',').map(Number).some(k=>K.has(k))))throw Error("light census");
const V=[...rotations].map(q=>q.split(',').map(Number)), n=V.length, D=V.map(a=>V.map(b=>9-a.filter(k=>b.includes(k)).length));
let min=9;for(let i=0;i<n;i++)for(let j=0;j<i;j++)min=Math.min(min,D[i][j]);
const degree=D.map(row=>row.filter(d=>d>=1&&d<=5).length);
let diam=0;
for(let i=0;i<n;i++){
 const q=[i],d=new Int16Array(n).fill(-1);d[i]=0;
 for(let j=0;j<q.length;j++)for(let k=0;k<n;k++)if(d[k]<0&&D[q[j]][k]<=5){d[k]=d[q[j]]+1;q.push(k);}
 if(q.length!==n)throw Error("disconnected radius five");
 diam=Math.max(diam,...d);
}
const Jinv=pow(2**19%p,p-2,p),R0=2*Jinv%p*Jinv%p;
const reflect=k=>R0*pow(k,p-2,p)%p;
const classes=[...types.values()], reflectTypes=classes.map(r=>{
 const image=r.bank.map(reflect);
 for(let i=0,q=image;i<64;i++,q=q.map(k=>k*s%p)){
   const j=classes.findIndex(v=>v.bank.join()===order(q).join());if(j>=0)return j;
 }
 return -1;
});
if(min!==5||diam!==6||Math.min(...degree)!==6||Math.max(...degree)!==9||reflectTypes.join()!=="1,0,3,2")throw Error("exchange census");
console.log({totals,types:classes,banks:n,min,diam,reflectTypes});

