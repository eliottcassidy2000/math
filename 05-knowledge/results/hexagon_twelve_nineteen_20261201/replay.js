// node replay.js
const assert=(x,m="check failed")=>{if(!x)throw Error(m)};
const mod=(x,p)=>(x%p+p)%p;
const norm=([x,y])=>Math.max(Math.abs(x),Math.abs(y),Math.abs(x+y));
const rotate=([x,y])=>[-y,x+y];
const P=[];
for(let x=-2;x<=2;x++)for(let y=-2;y<=2;y++)if(norm([x,y])<=2)P.push([x,y]);
const key=P=>P.join(),id=(p)=>P.findIndex(z=>key(z)===key(p));
const lines=[];
for(let d=0;d<3;d++)for(let k=-2;k<=2;k++)lines.push(P.flatMap(([x,y],i)=>[x,y,x+y][d]===k?[i]:[]));
const c=id([0,0]),inner=P.flatMap((p,i)=>norm(p)===1?[i]:[]);
const corners=[], mids=[];
for(let j=0,v=[2,0],u=[1,1];j<6;j++,v=rotate(v),u=rotate(u)){corners.push(id(v));mids.push(id(u));}
const has=M=>i=>M.includes(i);
const oblique=[1,3,6,8,11,13].map(j=>[lines[j].filter(has(mids)),lines[j].filter(has(inner))]);
const side=mids.map(i=>lines.find(l=>l.length===3&&l.includes(i)));
assert(side.every((s,j)=>s.includes(corners[j])&&s.includes(corners[(j+1)%6])));
let actual=[],count=0,permCount=0;
const u=Array(19).fill(0);
function test(){
 permCount++;
 const R=(v)=>38-v.reduce((z,i)=>z+u[i],0);
 for(let k=0;k<2;k++){
  const x=mids[k],y=mids[k+2],z=mids[k+4];
  function b(i,j){return R(oblique.find(([q])=>q.includes(i)&&q.includes(j))[1]);}
  const A=b(x,y), B=b(y,z), C=b(z,x);
  if((A+B+C)%2)return;
  u[x]=(A+C-B)/2;u[y]=(A+B-C)/2;u[z]=(B+C-A)/2;
 }
 const pre=[c,...inner,...mids].map(i=>u[i]);
 if(pre.some(y=>y<1||y>19) || new Set(pre).size!==13)return;
 const L=Array.from({length:19},(_,i)=>i+1).filter(x=>!pre.includes(x));
 for(const x of L){
  u[corners[0]]=x;
  for(let j=0;j<5;j++)u[corners[j+1]]=38-u[corners[j]]-u[mids[j]];
  if(corners.some(i=>!L.includes(u[i]))||new Set(corners.map(i=>u[i])).size!==6)continue;
  if(lines.every(l=>R(l)===0)){actual.push(u.slice());count++;}
 }
}
function rec(k,sum,mask){
 if(k===6){if(!sum)test();return;}
 let lo=[],hi=[];
 for(let i=1;i<=19;i++)if(!(mask>>i&1))lo.push(i);
 hi=lo.slice().reverse();
 if(sum<lo.slice(0,6-k).reduce((a,b)=>a+b,0)||sum>hi.slice(0,6-k).reduce((a,b)=>a+b,0))return;
 for(const v of lo){u[inner[k]]=v;rec(k+1,sum-v,mask|1<<v);}
}
for(let v=1;v<=8;v++){u[c]=v;rec(0,38-2*v,1<<v);}
assert(actual.length===12);
const seen=new Set(actual.map(key)),o=new Set();
for(let d=0;d<2;d++){
 let p=P.map(([x,y])=>d?[y,x]:[x,y]);
 for(let j=0;j<6;j++){o.add(key(p.map(v=>actual[0][id(v)])));p=p.map(rotate);}
}
assert(o.size===12&&[...o].every(a=>seen.has(a)));
const sol=actual[0];
console.log("normalized boards:",count,"inner words tried:",permCount,
            "one integer solution in axial x-then-y order:",sol,"center",sol[c]);
assert(actual.every(t=>t[c]===5&&inner.map(i=>t[i]).sort((a,b)=>a-b).join()==="1,2,4,6,7,8"));
function rank(A,p){A=A.map(r=>r.slice());let t=0;for(let j=0;j<A[0].length;j++){
 let k=A.findIndex((r,i)=>i>=t&&r[j]);if(k<0)continue;
 [A[t],A[k]]=[A[k],A[t]];
 for(let i=t+1;i<A.length;i++)if(A[i][j]){
  const u=A[i][j],v=A[t][j];A[i]=A[i].map((x,l)=>mod(v*x-u*A[t][l],p));
 }
 t++;
 }return t;}
for(let r=1;r<=8;r++){
 const F=[];for(let x=-r;x<=r;x++)for(let y=-r;y<=r;y++)if(norm([x,y])<=r)F.push([x,y]);
 const A=[];for(let d=0;d<3;d++)for(let k=-r;k<=r;k++)A.push(F.map(([x,y])=>Number([x,y,x+y][d]===k)));
 const rim=F.map(norm).map(x=>x===r),O=A.map(r=>r.filter((_,i)=>rim[i]));
 for(const p of [2,3,5,19,1009]){
  assert(rank(A,p)===6*r);
  assert(rank(O,p)===6*r-1-2*Math.floor((r-1)/2));
 }
 const N=F.length;
 assert(new Set(F.map(([x,y])=>mod(r*x-(r+1)*y,N))).size===N);
}
const p=19;const f=([x,y])=>mod(x+8*y,p);
assert(new Set(P.map(f)).size===19&&P.every(v=>f(rotate(v))===8*f(v)%p));
const fourth=new Set(Array.from({length:p-1},(_,i)=>(i+1)**4%p));
const sq=new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p));
assert(fourth.size===9&&[...fourth].every(y=>sq.has(y)&&!sq.has(8*y%p)));
const H=new Set(Array.from({length:p},(_,i)=>i));for(const y of [0,...fourth])for(const z of [0,...fourth])H.delete((y+z)%19);
assert(!H.size&&!fourth.has(79%19));

const perm=function* (s){if(!s.length){yield [];return;}for(let i=0;i<s.length;i++)for(const p of perm(s.filter((_,j)=>i!==j)))yield [s[i],...p];};
const A=[...perm([0,1,2,3,4])], ii=Array.from({length:5},()=>Array(5).fill(-1));
let pair=0;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)ii[i][j]=ii[j][i]=pair++;
const arc=(t,i,j)=>((t>>ii[i][j]&1)===1)===(i<j);
function trans(t,p){let v=0;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)if(arc(t,p[i],p[j]))v|=1<<ii[i][j];return v;}
function canon(t){return Math.min(...A.map(p=>trans(t,p))); }
const ot=Array.from({length:1024},(_,t)=>canon(t));
const cl=[...new Set(ot)];
const self=cl.filter(t=>ot[t^1023]===t);
assert(cl.length===12&&self.length===8);
console.log("five-site census (rep,count,converse):",cl.map(t=>[t,A.filter(p=>p.slice(1).every((q,i)=>arc(t,p[i],q))).length,ot[t^1023]]));

let mm=1e9,ss=1e9,a1=0,a2=0,masks=[];
for(let i=0;i<19;i++)for(let j=i+1;j<19;j++)for(let k=j+1;k<19;k++)for(let h=k+1;h<19;h++){
 const marks=[i,j,k,h];
 const err=lines.map(l=>5*(l.length+15*marks.filter(v=>l.includes(v)).length)-79);
 const m=Math.max(...err.map(Math.abs)),s=err.reduce((a,b)=>a+b*b,0);
 if(m<mm){mm=m;a1=0;masks=[];}if(m===mm){a1++;masks.push(marks);}
 if(s<ss){ss=s;a2=0;}if(s===ss)a2++;
}
assert(mm===59&&ss===12510&&a1===6&&a2===6);
assert(masks.every(M=>lines.map(l=>(5*(l.length+15*M.filter(v=>l.includes(v)).length)-79)**2).reduce((a,b)=>a+b,0)===ss));
console.log("best fourth-power placements:",a1,"maximum scaled deviation",mm,"sum of squared scaled deviations",ss);
