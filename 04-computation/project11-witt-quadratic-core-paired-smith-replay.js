
const P=32, m=5, mod=x=>((x%P)+P)%P;
function theta(x){return x.flatMap((a,i)=>i%2?[]:[mod(-x[i+1]),mod(a-x[i+1])]);}
function val(x){if(!x)return m;let v=0;while(!(x&1)){x>>=1;v++;}return v;}
function smith(rows){
 const A=rows.map(r=>r.slice()),n=A.length,k=A[0]?.length??0,res=[];
 for(let h=0;h<Math.min(n,k);h++){
  let v=m,a=h,b=h;for(let i=h;i<n;i++)for(let j=h;j<k;j++)if(val(A[i][j])<v){v=val(A[i][j]);a=i;b=j;}
  if(v===m)break;
  [A[h],A[a]]=[A[a],A[h]];for(const row of A)[row[h],row[b]]=[row[b],row[h]];
  const q=1<<v, u=A[h][h]/q;let inv=1;while(mod(inv*u)!==1)inv+=2;
  for(let j=h;j<k;j++)A[h][j]=mod(A[h][j]*inv);
  for(let i=h+1;i<n;i++){const q0=A[i][h]/q;for(let j=h;j<k;j++)A[i][j]=mod(A[i][j]-q0*A[h][j]);}
  res.push(v);
 }
 return res;
}
function M(B){const C=B.concat(B.map(theta));return B[0].map((_,i)=>C.map(x=>x[i]));}
function params(B){
 const r=B.length,S=smith(M(B));
 if(S.slice(0,r).some(x=>x!==0)||S.length<r)throw Error("unsaturated");
 const v=S.slice(r);while(v.length<r)v.push(m);
 return v;
}
let seed=419;function rnd(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>23;}
let hits=0,Pf={};
for(let k=0;k<6000;k++){
 const n=2*(2+(rnd()%3)),r=2+(rnd()%(n-1));const B=Array.from({length:r},(_,j)=>Array.from({length:n},(_,i)=>i<r?mod((i===j?1:0)+2*rnd()):mod(rnd())));
 const v=params(B);
 for(let j=1;j<=m;j++)if(v.filter(x=>x===j).length%2)throw Error(JSON.stringify(v));
 const key=v.join(",");Pf[key]=(Pf[key]??0)+1;hits++;
}
const make=(z,pos,inf)=>{
 const n=2*(z+2*pos.length+inf),B=[];let h=0;
 const e=(axis,coord)=>Array.from({length:n},(_,k)=>+(k===2*axis+coord));
 for(let i=0;i<z;i++)B.push(e(h++,0));
 for(const v of pos){
  B.push(e(h,0));const a=e(h,1);a[2*(h+1)]=1<<v;B.push(a);h+=2;
 }
 for(let i=0;i<inf;i++){B.push(e(h,0),e(h,1));h++;}
 return B;
};
const sample=[[1,[1,3],1],[0,[2,2,4],0],[3,[],1],[0,[],3]].map(([z,v,t])=>params(make(z,v,t)));
require('node:assert/strict').deepEqual(sample,[[0,1,1,3,3,5,5],[2,2,2,2,4,4],[0,0,0,5,5],[5,5,5,5,5,5]]);console.log({hits,distinctProfiles:Object.keys(Pf).length,sample});
