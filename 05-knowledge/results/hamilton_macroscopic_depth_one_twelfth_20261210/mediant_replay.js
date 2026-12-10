function masks(q,fn){function go(i,last,first,a){if(i===q){fn(a);return}go(i+1,false,first,a);if(!last&&!(i===q-1&&first))go(i+1,true,first||i===0,a.concat(i))}go(0,false,false,[])}
function stat(q,r,a){let p=Array.from({length:q},(_,i)=>i);for(let i of a)[p[i],p[(i+1)%q]]=[p[(i+1)%q],p[i]];let seen=[],cs=[];for(let i=0;i<q;i++)if(!seen[i]){let j=i,l=0,w=0;do{seen[j]=1;l++;const d=(p[j]-j+q+1)%q-1;w+=r+d;j=(j+r+d)%q}while(i!==j);cs.push([w/q,l])}return cs}
function choices(q,r,B){let a=[];for(let w=1;w<=r;w++)for(let l=Math.ceil(w*q/(r+B));l<=Math.floor(w*q/(r-B))&&l<=q;l++)a.push([w,l]);return a}
function bound(q,r,B){let L=choices(q,r,B),D=Array.from({length:r+1},()=>Array(q+1).fill(-Infinity));D[0][0]=0;for(let w=1;w<=r;w++)for(let l=1;l<=q;l++)for(let [a,b] of L)if(a<=w&&b<=l)D[w][l]=Math.max(D[w][l],D[w-a][l-b]+1);return D[r][q]}
function stern(q,r,B){
 let lo=[0,1],hi=[1,1];
 const inside=([w,l])=>Math.abs(q*w-r*l)<=B*l;
 const lin=(a,b)=>{
  const D=b[0]*a[1]-a[0]*b[1];
  if(D!==1)throw Error("not unimodular");
  const k=b[0]*q-b[1]*r,n=a[1]*r-a[0]*q;
  return [k+n,n*(q*b[0]-r*b[1])];
 };
 while(true){
  if(inside(lo)&&inside(hi))return lin(lo,hi);
  const a=[lo[0]+hi[0],lo[1]+hi[1]], d=q*a[0]-r*a[1];
  if(d===0)return [q/a[1],0];
  if(d<0)lo=a;else hi=a;
 }
}
let tests=0;for(let q=5;q<=30;q++)for(let r=2;r<=q/2;r++)for(let B=1;B<r;B++){
  if(stern(q,r,B)[0]!==bound(q,r,B))throw Error([q,r,B,stern(q,r,B),bound(q,r,B)]);
  tests++;
}
console.log(tests);
function jumpStern(q,r,B){
 let lo=[0,1],hi=[1,1],u=r,v=q-r;
 while(true){
  if(u<=B*lo[1]&&v<=B*hi[1]){
   const k=hi[0]*q-hi[1]*r,n=lo[1]*r-lo[0]*q;
   return [k+n,n*v];
  }
  if(u===v)return [q/(lo[1]+hi[1]),0];
  if(u>v){
   let k=Math.floor((u-1)/v);
   if(v<=B*hi[1])k=Math.min(k,Math.ceil((u-B*lo[1])/(v+B*hi[1])));
   lo=[lo[0]+k*hi[0],lo[1]+k*hi[1]];u-=k*v;
  }else{
   let k=Math.floor((v-1)/u);
   if(u<=B*lo[1])k=Math.min(k,Math.ceil((v-B*hi[1])/(u+B*lo[1])));
   hi=[hi[0]+k*lo[0],hi[1]+k*lo[1]];v-=k*u;
  }
 }
}
let seed=891349;
const random=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)%n);
for(let i=0;i<10000;i++){
 const q=5+random(15000),r=2+random(Math.floor(q/2)-1),B=1+random(r-1);
 const a=jumpStern(q,r,B),b=stern(q,r,B);
 if(a.join()!==b.join())throw Error([q,r,B,a,b]);
}
console.log("10000 accelerated cases");
