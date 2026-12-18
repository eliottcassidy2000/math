const T=[[1,9,10],[1,7,8],[1,3,4],[2,14,15],[2,11,13],[2,6,8],[3,9,12],[3,7,10],[4,12,15],[4,5,9],[5,12,14],[5,11,15],[6,11,14],[6,7,13],[8,10,13]];
const D=[1,3,5].map(a=>Array.from({length:5},(_,i)=>{let x=a*2**i%31;return Math.min(x,31-x)}));
const type=T.map(t=>D.findIndex(S=>t.filter(i=>S.includes(i)).length===1));
const port=T.map((t,i)=>t.find(d=>D[type[i]].includes(d)));
const V=T.map(t=>D.map(S=>[t.filter(x=>S.includes(x)).length,S.reduce((a,d,j)=>a+(t.includes(d)?(-2)**j:0),0)]));
const Q={},R={}, inv=Array(15).fill(0), cache=new Map;
function possible(v){
  let key=String(v);if(cache.has(key))return cache.get(key);
  let p=1;
  for(let i=0;i<15;i++)for(let j=0;j<v[i];j++){
    let d=i+1;p=((p<<d)|(p>>>(31-d))|(p>>>d)|(p<<(31-d)))&0x7fffffff;
  }
  const ok=!!(p&1);cache.set(key,ok);return ok;
}
function visit(j,k,a,b,c,x,y,z){
 if(!k){
   const v=[a,b,c];if(v.some(s=>s<5||s%3!==2)||[x,y,z].some(s=>(s%33+33)%33!==11))return;
   const key=String(v.map(s=>(s-5)/3));Q[key]=(Q[key]||0)+1;
   const ports=Array.from({length:3},()=>Array(15).fill(0)), edges=Array.from({length:3},()=>Array(15).fill(0));
   for(let l=0;l<15;l++)if(inv[l]){
     ports[type[l]][port[l]-1]+=inv[l];
     for(let d of T[l])edges[D.findIndex(S=>S.includes(d))][d-1]+=inv[l];
   }
   if(edges.some(v=>!possible(v)))return;
   (R[key]??=[0,0])[0]++;
   for(let i=0;i<3;i++)if(!possible(ports[i].map((s,j)=>s+ports[(i+1)%3][j])))return;
   R[key][1]++;return;
 }
 if(j===15)return;
 const [[A,X],[B,Y],[C,Z]]=V[j];
 for(let i=0;i<=k;i++){inv[j]=i;visit(j+1,k-i,a+i*A,b+i*B,c+i*C,x+i*X,y+i*Y,z+i*Z);}
 inv[j]=0;
}
visit(0,12,0,0,0,0,0,0);
for(let [base,expected] of [[[0,3,4],[330,30,0]],[[1,1,5],[225,100,0]],[[2,2,3],[275,275,225]]])
for(let i=0;i<3;i++){const k=String(base.slice(i).concat(base.slice(0,i)));
 if([Q[k],...R[k]].join()!==expected.join())throw Error(k);}
if(Object.keys(Q).length!==9)throw Error("other scalar profiles");
console.log(Q,R);
