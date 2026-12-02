

const mod=x=>(x%7+7)%7;
const F=Array.from({length:49},(_,i)=>[i/7|0,i%7]);
const N=F.map(([a,b])=>F.map(([c,d])=>mod((a-c)**2+(b-d)**2)));
const order=F.map((_,i)=>i).filter(i=>i!==0&&i!==7);
const idx=new Int8Array(49).fill(-1);order.forEach((a,i)=>idx[a]=i);
const rings=F.map((_,a)=>F.map((_,c)=>c*7+N[c][a]));
let count=new Uint8Array(343),need=new Uint8Array(49),inS=new Uint8Array(49),S=[],nodes=0,sol=[];
function put(a){inS[a]=1;S.push(a);for(let c=0;c<49;c++)if(++count[rings[a][c]]===4)need[c]++;}
function pop(a){inS[a]=0;S.pop();for(let c=0;c<49;c++)if(count[rings[a][c]]--===4)need[c]--;}
put(0);put(7);
function go(lo){
 nodes++;
 let pending=0,first=47;
 for(let c=0;c<49;c++)if(need[c]&&!inS[c]){
  const i=idx[c];if(i<lo)return;pending++;if(i<first)first=i;
 }
 if(pending+S.length>9)return;
 if(S.length===9){sol.push(S.slice());return;}
 let max=Math.min(first,47-(9-S.length));
 if(pending+S.length===9)max=first,lo=max;
 for(let i=lo;i<=max;i++){let a=order[i];put(a);go(i+1);pop(a);}
}
go(0);
console.log({nodes,count:sol.length,first:sol.slice(0,4)});

const inv=[0,1,4,5,2,3,6];
const norm=([a,b])=>mod(a*a+b*b);
function ctr(i,j,k){
 const [a,b]=F[i],[c,d]=F[j],[e,f]=F[k];
 const x=mod(2*(c-a)),y=mod(2*(d-b)),z=mod(2*(e-a)),t=mod(2*(f-b));
 const det=mod(x*t-y*z);if(!det)return -1;
 const u=norm(F[j])-norm(F[i]),v=norm(F[k])-norm(F[i]);
 return mod((u*t-v*y)*inv[det])*7+mod((v*x-u*z)*inv[det]);
}
const all=F.map((_,i)=>F.map((_,j)=>F.map((_,k)=>ctr(i,j,k))));
function close(inp,cap){
 const a=[...inp];let has=new Set(a);
 for(let k=2;k<a.length;k++)for(let j=1;j<k;j++)for(let i=0;i<j;i++){
  const x=all[a[i]][a[j]][a[k]];
  if(x>=0&&!has.has(x)){a.push(x);has.add(x);if(a.length>cap)return null;}
 }
 return a.sort((x,y)=>x-y);
}

const orbitHist={};for(let a=1;a<49;a++)if(a%7){const t=close([0,7,a],49).length;orbitHist[t]=(orbitHist[t]??0)+1;}
console.log({orbitHist});if(orbitHist[49]!==42)throw Error("eight");
const inv2=[0,1,4,5,2,3,6];
const mul=([a,b],[c,d])=>[mod(a*c-b*d),mod(a*d+b*c)];
const A=F.map(x=>{let z=[1,0],a=[1];for(let k=1;k<=5;k++){z=mul(z,x);a.push(...z);}return a;});

const scan=(l,m)=>{let p=[];const rec=(a,s)=>{if(a.length===l){if(!s)p.push(a);return;}for(let v=0;v<=s;v++)rec([...a,v],s-v);};rec([],m);return p;};

const good=[],hist={}; let without=0;
for(const R of sol){
 const Dlist=[];
 for(let m=0;m<1<<R.length;m++){
  const N=R.filter((_,i)=>m>>i&1),P=R.filter((_,i)=>!(m>>i&1));if(N.length<6||!P.length)continue;
  const W=A[0].map((_,k)=>N.reduce((x,i)=>x+A[i][k],0));
  if(scan(P.length,N.length).some(s=>W.every((w,k)=>!mod(s.reduce((x,n,j)=>x+n*A[P[j]][k],0)-w))))Dlist.push(N);
 }
 hist[Dlist.length]=(hist[Dlist.length]??0)+1;
 if(!Dlist.length){without++;continue;}
 let bad=null;
 for(let a=0;a<49;a++)if(!R.includes(a))for(let v=1;v<=6;v++){
  if(!Dlist.some(D=>D.every(d=>N[a][d]!==v))){bad=[a,v];break;}
 }
 if(!bad)good.push(R);
}
console.log({hist,without,good}); if(sol.length!==69||hist[0]!==24||hist[8]!==36||hist[9]!==9||good.length)throw Error("nine");
