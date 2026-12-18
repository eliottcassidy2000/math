function search(k,maxC,strict,wheel=false) {
function sig(A){let s="",a=A.slice(1).map((v,i)=>v-A[i]);while(a.length>1)a=a.slice(1).map((v,i)=>{let d=v-a[i];s+=d>0?"+":d<0?"-":"0";return Math.abs(d)});return [s,a[0]]}
let best=maxC+1,total=0,leastSpan=1e9,example;
let M=new Map;
function go(x){
 if(x.length<k){for(let e=1;e<=maxC;e++)go([...x,x.at(-1)+e]);return;}
 const s=sig(x)[0];if(strict&&s.includes("0"))return;
 const sum=x.reduce((a,b)=>a+b), u=x.map(i=>k*i-sum),key=[s,(u[0]%k+k)%k,...Array.from({length:k-2},(_,i)=>u.reduce((a,b)=>a+b**(i+2),0))].join();
 let bank=M.get(key);if(!bank)M.set(key,bank=[]);
 for(const v of bank){
  const L=Math.min(u[0],v[0]),U=u.map(t=>(t-L)/k),V=v.map(t=>(t-L)/k),R=Math.max(U.at(-1),V.at(-1));
  const ci=Math.max(...x.slice(1).map((y,i)=>y-x[i]),...V.slice(1).map((y,i)=>y-V[i]));
  if(ci>best)continue;
  for(let b=1;b+Math.max(U[0],V[0])<=Math.min(best,maxC);b++)
  for(let c=1;c+R-Math.min(U.at(-1),V.at(-1))<=Math.min(best,maxC);c++)
  for(let a=1;a<=Math.min(best,maxC);a++)
  for(let d=1;d<=Math.min(best,maxC);d++){
   const X=[0,a,...U.map(i=>i+a+b),a+b+R+c,a+b+R+c+d],Y=[0,a,...V.map(i=>i+a+b),a+b+R+c,a+b+R+c+d];
   const [f,q]=sig(X),[g,r]=sig(Y);if(f!==g||q===r||(strict&&f.includes("0")))continue;
if(wheel&&[3,5,7,11,13].some(p=>new Set([...X,...Y].map(t=>t%p)).size===p))continue;
   const cap=Math.max(a,b+Math.max(U[0],V[0]),c+R-Math.min(U.at(-1),V.at(-1)),d,ci);
   if(cap<best){best=cap;total=0;leastSpan=1e9;}
   if(cap!==best)continue;total++;
   if(X.at(-1)<leastSpan){leastSpan=X.at(-1);example=[X,Y,q,r];}
  }
 }
 bank.push(u);
}
go([0]);return {k,maxC,strict,best,total,leastSpan,example};
}

const cases=[[4,35,true,35,6,116],[4,35,false,20,2,70],[5,24,true,25,0,1000000000],[5,24,false,25,0,1000000000]];
for(const [k,C,s,B,n,S] of cases) {
 const o=search(k,C,s);
 if(o.best!==B||o.total!==n||o.leastSpan!==S)throw Error(JSON.stringify(o));
 console.log(o);
}

function quintets(H) {
 let M=new Map,n=0,same=0;
 function sig(x){let y=x.slice(1).map((v,i)=>v-x[i]),s="";
  while(y.length>1)y=y.slice(1).map((v,i)=>{let d=v-y[i];s+=Math.sign(d)+1;return Math.abs(d)});return s;
 }
 for(let a=1;a<=H;a++)for(let b=1;b<=H;b++)for(let c=1;c<=H;c++)for(let d=1;d<=H;d++){
  const x=[0,a,a+b,a+b+c,a+b+c+d],S=x.reduce((s,v)=>s+v),u=x.map(y=>5*y-S);
  const k=[(u[0]%5+5)%5,...[2,3,4].map(j=>u.reduce((s,v)=>s+v**j,0))].join();
  const s=sig(x),P=M.get(k);
  if(P){n+=P.length;for(const t of P)if(t===s)same++;P.push(s);}else M.set(k,[s]);
 }
 return [n,same];
}
const q=quintets(40);
if(q[0]!==132||q[1]!==0)throw Error(JSON.stringify(q));
const jo=search(4,21,false,true);
if(jo.best!==21||jo.total!==2||jo.leastSpan!==72)throw Error(JSON.stringify(jo));
console.log(q,jo);
