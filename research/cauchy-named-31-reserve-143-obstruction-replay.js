// Exact replay of the 143-progression obstruction.
const P=[[[0,1,3],[0,4,12],[0,5,14],[0,6,16],[0,7,18]],[[0,1,5],[0,2,10],[0,3,14],[0,6,18],[0,7,16]],[[0,1,7],[0,2,11],[0,3,15],[0,4,14],[0,5,13]],[[0,1,9],[0,2,5],[0,4,15],[0,6,19],[0,7,17]],[[0,1,11],[0,2,7],[0,3,19],[0,4,13],[0,6,14]],[[0,1,12],[0,2,6],[0,3,13],[0,5,22],[0,7,15]],[[0,1,13],[0,2,22],[0,3,7],[0,5,15],[0,6,23]],[[0,1,14],[0,2,23],[0,3,9],[0,4,20],[0,5,12]],[[0,1,15],[0,2,9],[0,3,21],[0,4,23],[0,5,11]],[[0,1,17],[0,2,27],[0,3,8],[0,7,20],[0,9,19]],[[0,1,21],[0,2,14],[0,3,27],[0,5,23],[0,6,15]],[[0,1,23],[0,2,15],[0,3,20],[0,4,10],[0,5,24]],[[0,1,25],[0,2,19],[0,3,11],[0,4,22],[0,5,21]],[[0,1,27],[0,2,18],[0,3,25],[0,7,21],[0,8,19]],[[0,1,29],[0,4,17],[0,5,25],[0,7,23],[0,9,21]],[[0,1,18],[0,2,28],[0,4,25],[0,7,22],[0,8,20]],[[0,1,19],[0,2,26],[0,3,23],[0,4,21],[0,6,22]],[[0,1,20],[0,2,24],[0,3,26],[0,4,18],[0,6,21]],[[0,1,4],[0,2,12],[0,5,16],[0,6,13],[0,8,17]],[[0,1,6],[0,2,13],[0,3,10],[0,4,16],[0,8,22]],[[0,1,8],[0,2,21],[0,3,16],[0,4,9],[0,6,17]],[[0,1,10],[0,2,8],[0,3,18],[0,4,11],[0,5,17]],[[0,1,26],[0,2,16],[0,3,12],[0,4,24],[0,8,18]]];
const N=31, mod=x=>(x%N+N)%N, key=(a,b)=>Math.min(a,b)*N+Math.max(a,b);
const d=(a,b)=>Math.min(mod(a-b),mod(b-a)), tk=a=>a.slice().sort((x,y)=>x-y).join(",");
const sc=[1,3,5], ds=sc.map(s=>Array.from({length:5},(_,i)=>d(0,s*2**i))), clr=(a,b)=>ds.findIndex(x=>x.includes(d(a,b)));
const gone=new Set, Z=Array.from({length:3},()=>Array.from({length:5},()=>[]));
for(let K of P)for(let t of K)for(let s=0;s<N;s++)gone.add(tk(t.map(x=>mod(x+s))));
if(4495-gone.size!==930)throw Error("wrong reserve");
for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)for(let c=b+1;c<N;c++)if(!gone.has(tk([a,b,c]))){
 let es=[[a,b],[a,c],[b,c]],co=es.map(([u,v])=>clr(u,v));
 if(new Set(co).size===1)continue;
 let i=co.findIndex(v=>co.filter(w=>w===v).length===1);
 let [u,v]=es[i], C=co[i], I=ds[C].indexOf(d(u,v));
 if(co.some((x,j)=>j!==i&&x!==(C+2)%3))throw Error("mixed type");
 const W=j=>(-2)**j, wc=es.reduce((s,[u,v],j)=>s+(j===i?0:W(ds[co[j]].indexOf(d(u,v)))),0);
 if((wc-[1,5,9][C]*W(I))%11)throw Error("charge ratio");
 Z[C][I].push({id:key(u,v),b:(1<<u)^(1<<v), F:es.filter((_,j)=>j!==i).map(e=>key(...e))});
}
if(Z.flat().some(r=>r.length!==31||new Set(r.map(x=>x.id)).size!==31))throw Error("singleton lookup");
function patterns(n){
 const out=new Map;
 function scan(i,left,v){
  if(i<4){for(let x=0;x<=left;x++)scan(i+1,left-x,[...v,x]);return;}
  const a=[...v,left];
  if(a.reduce((s,x,j)=>s+x*(-2)**j,0)%11)return;
  const k=a.map((_,t)=>a.slice(t).concat(a.slice(0,t)).join("")).sort()[0];out.set(k,k.split("").map(Number));
 }
 scan(0,n,[]);return [...out.values()];
}
function closed(a){
 const vals=a.flatMap((x,j)=>Array(x).fill(1<<j));
 return Array.from({length:1<<vals.length},(_,m)=>vals.reduce((s,x,j)=>s+((m>>j&1)?x:-x),0)).some(x=>x%31===0);
}
if(patterns(1).length||patterns(2).length||patterns(3).map(String).join()!=="0,0,0,2,1"||
 patterns(4).map(String).join()!=="0,1,0,1,2"||patterns(4).some(closed)||patterns(7).length!==6||patterns(7).some(closed))throw Error("short walks");
let profiles=[];
for(let A=0;A<=12;A++)for(let B=0;B<=12-A;B++){
 let C=12-A-B;if([A,B,C].some(x=>x===1||x===2))continue;
 let p=[2*A+C,A+2*B,B+2*C].map(x=>(x-5)/3);
 if(p.some(x=>x<0||x%1)||p.join()>[p[1],p[2],p[0]].join()||p.join()>[p[2],p[0],p[1]].join())continue;
 profiles.push([p,[A,B,C]]);
}
if(JSON.stringify(profiles.sort())!=="[[[0,3,4],[0,7,5]],[[1,1,5],[0,4,8]],[[2,2,3],[3,4,5]]]")throw Error(JSON.stringify(profiles));
function makeFill(c){
 const S=Array.from({length:5},(_,i)=>Array.from({length:N},(_,s)=>mod(s+sc[c]*2**i)));
 const e=S.map((row,i)=>row.map((_,s)=>key(s,mod(s-sc[c]*2**i))));
 const a=new Int16Array(N),b=new Int16Array(N),R=new Int16Array(N),hole=new Uint8Array(961);
 function run(st,test){
  a.set(st);
  for(let i=4;i>=0;i--){
   for(let s=0;s<N;s++){let x=1-hole[e[i][s]]-a[s]-a[S[i][s]];if(test&&x!==0&&x!==1)return false;b[s]=x;}
   a.set(b);
  }
  return true;
 }
 return arr=>{
  for(let x of arr)hole[x]=1;R.fill(0);run(R,false);
  let q=a.reduce((s,v)=>s+v,0)/33;
  for(let s=0;s<N;s++)R[s]=(a[s]-q)/2;
  let out=Number.isInteger(q)&&R.every((v,s)=>2*v===a[s]-q&&(v===0||v===1))&&run(R,true)&&a.every((v,s)=>v===R[s]);
  for(let x of arr)hole[x]=0;return out;
 };
}
let result=[],partial=[];
for(let shift=0;shift<3;shift++){
 let Y=(1+shift)%3, Bc=(2+shift)%3, fill=makeFill(Y), ix=new Map();
 let h0=[],x=0;for(let i=0;i<5;i++){let v=mod(x+sc[Y]*2**i);h0.push(key(x,v));x=v;}
 if(!fill(h0))throw Error("rainbow control");
 for(let i=0;i<5;i++)for(let j=0;j<N;j++)for(let k=j+1;k<N;k++)for(let l of Z[Y][(i+1)%5]){
  let a=Z[Y][i][j],b=Z[Y][i][k],v=a.b^b.b^l.b;
  if(!ix.has(v))ix.set(v,[]);ix.get(v).push([a,b,l]);
 }
 let bc=0,joined=0,disj=0,ok=0;
 for(let o=0;o<5;o++){
  const i=(o+1)%5,j=(o+3)%5,k=(o+4)%5,base=Z[Bc][i].find(r=>r.id===mod(sc[Bc]*2**i));
  if(!base)throw Error("anchor");
  for(let r of Z[Bc][j])for(let p=0;p<N;p++)for(let q=p+1;q<N;q++){
   bc++;let b=Z[Bc][k][p],c=Z[Bc][k][q],A=[base,r,b,c],v=base.b^r.b^b.b^c.b;
   let hole=A.flatMap(x=>x.F);if(new Set(hole).size!==8)continue;
   for(let D of ix.get(v)??[]){
    joined++;let h=hole.concat(D.map(x=>x.id));
    if(new Set(h).size!==11||new Set(D.flatMap(x=>x.F)).size!==6)continue;
    disj++;if(fill(h)){ok++;partial.push({shift,v, B:A, A:D});}
   }
  }
 }
 result.push([bc,joined,disj,ok]);
}
if(JSON.stringify(result)!=="[[72075,8875,5566,5],[72075,7855,4764,3],[72075,6865,4025,0]]")throw Error(JSON.stringify(result));
let final=[], win=null;
for(let {shift,v,A,B} of partial){
 let X=shift,Zc=(2+shift)%3,fx=makeFill(X),fz=makeFill(Zc),byMask=Z[X].map(arr=>new Map(arr.map(e=>[e.b,e])));
 let first=A.flatMap(x=>x.F),second=B.map(x=>x.id),cnt=[0,0,0,0];
 let patterns5=[];for(let i=0;i<5;i++)for(let j=i;j<5;j++)for(let k=j;k<5;k++)for(let l=k;l<5;l++)for(let m=l;m<5;m++)
 if([i,j,k,l,m].reduce((s,z)=>s+(-2)**z,0)%11===0)patterns5.push([i,j,k,l,m]);
 for(let pat of patterns5){
  function go(i,mask,picked,last){
   if(i===4){let z=byMask[pat[4]].get(mask^v);if(!z||(pat[4]===pat[3]&&z.id<=last))return;cnt[0]++;
    let C=[...picked,z], h=first.concat(C.map(x=>x.id)), k=second.concat(C.flatMap(x=>x.F));
    if(new Set(h).size!==11||new Set(k).size!==14)return;cnt[1]++;
    if(!fx(h))return;cnt[2]++;
    if(!fz(k))return;cnt[3]++;win??={shift,A:A.map(x=>x.id),B:B.map(x=>x.id),C:C.map(x=>x.id)};return;
   }
   for(let z of Z[X][pat[i]])if(i===0||pat[i]!==pat[i-1]||z.id>last)go(i+1,mask^z.b,[...picked,z],z.id);
  }
  go(0,0,[],0);
 }
 final.push({shift,cnt});
}
if(win||JSON.stringify(final.map(x=>x.cnt))!=="[[75,30,0,0],[75,29,0,0],[75,14,0,0],[75,14,0,0],[75,17,0,0],[75,19,0,0],[75,29,0,0],[75,22,0,0]]")throw Error(JSON.stringify({final,win}));
console.log({result,final,win});

