'use strict';
function assert(x,msg){if(!x)throw Error(msg);}
const L=387060001,U=389200000, S=new Uint8Array(U-L+1);
for(let d=2;d*d<=U;d++){
  let f=2;while(f*f<=d&&d%f)f++;
  if(f*f>d)for(let x=Math.max(d*d,Math.ceil(L/d)*d);x<=U;x+=d)S[x-L]=1;
}
const p=[];for(let i=0;i<S.length;i++)if(!S[i])p.push(L+i);
const k=p.indexOf(387096383),l=-128,r=100000;
assert(p[k-1]===387096133,'prime endpoints');
const A=Int32Array.from(p.slice(k+l-228,k+r+1));let n=A.length;
function fold(){n--;for(let i=0;i<n;i++)A[i]=Math.abs(A[i+1]-A[i]);}
for(let d=0;d<228;d++)fold();

const hot=[];
for(let t=0;t<=7;t++){const H=[];for(let i=0;i<n;i++)if(A[i]>4)H.push([i+t+l,A[i]]);hot.push(H);fold();}
const rec=[];
for(let s=0;s<hot.length;s++){
 let b=new Map();for(let d=s;d<hot.length;d++)for(const [j] of hot[d])b.set(j,d-s+1);
 const u=Math.min(...b.keys()),v=Math.max(...b.keys()),w=[];
 for(let i=u;i<=v;i++)w.push(b.get(i)||0);
 let row=new Map([[0,[0,1n]]]);
 for(const x of [...w,0]){
  const q=new Map;
  for(let h=x;h<=7;h++)for(const [j,[c,N]] of row){
   const z=c+Number(h>0)+Math.max(0,j-h),m=q.get(h);
   if(!m||z<m[0])q.set(h,[z,N]);else if(z===m[0])m[1]+=N;
  }row=q;
 }const [cost,count]=row.get(0);rec.push([228+s,hot[s].length,cost,Number(count),w]);
}
assert(p[k+l]===387093647&&p[k+r]===389072647&&p[k+224]===387100793,'endpoints');
assert(rec.map(z=>z[2]).join()==='18,12,11,8,7,3,2,0','costs');
assert(rec.map(z=>z[3]).join()==='81,81,91,10,10,1,1,1','counts');
assert(JSON.stringify(hot.slice(-3))==='[[[224,6]],[[224,6]],[]]','return');
console.log(rec);

function checksumFixture(){
 const primes=[];
 for(let x=191903031;x<=191918031;x+=2){let q=3;while(q*q<=x&&x%q)q+=2;if(q*q>x)primes.push(x);}
 const k=primes.indexOf(191913031),P=primes.slice(k-242,k+121),m=56;
 assert(P.length===363&&P[241]===191912783,'fixture');
 const Q=[P[0]];
 for(let i=1;i<P.length;i++)Q.push(Q[i-1]+1+(P[i]-P[i-1]-1)%m);
 const max=(P.at(-1)-Q.at(-1))/m;
 assert(Number.isInteger(max)&&max>=0,'lift budget');
 const W=new Int32Array(P.length);
 const cut=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0;
 const target=[[11,56],[43,24],[96,6],[97,6],[104,8],[106,6],[107,6]];
 const rows=new Map;
 function report(){
  const i=(W[241]-P[241])/m,j=(W[242]-P[242])/m,key=i+','+j;
  const r=rows.get(key)||{i,j,n:0,f:0};r.n++;rows.set(key,r);
  const D=W.slice();let len=D.length;
  function f(){len--;for(let l=0;l<len;l++)D[l]=Math.abs(D[l+1]-D[l]);}
  for(let d=0;d<172;d++)f();
  let fail=target.some(([x,h])=>D[x+70]>h);
  for(let d=0;d<=63;d++){
   for(let x=d-70;x<=120;x++)if(d>=cut(x)&&d<=Math.max(cut(x),cut(x-1))&&D[x+70-d]>4)fail=true;
   if(fail)break;f();
  }r.f+=Number(fail);
 }
 // Suffix feasibility for nondecreasing offsets. The last offset is fixed by the right anchor.
 const good=Array.from({length:P.length},()=>Array(max+1).fill(false));
 good.at(-1)[max]=true;
 for(let s=P.length-2;s>=0;s--)for(let t=max,v=false;t>=0;t--){
  v||=good[s+1][t];const x=Q[s]+m*t;good[s][t]=v&&x%3!==0&&x%5!==0;
 }
 function go(s,last){if(s===P.length){report();return;}
  for(let t=last;t<=max;t++)if(good[s][t]){W[s]=Q[s]+m*t;go(s+1,t);}
 }
 W[0]=P[0];go(1,0);
 const R=[...rows.values()].sort((a,b)=>a.i-b.i||a.j-b.j);
 const expected=[[0,-4,320,32],[0,-3,320,0],[0,0,32,0],[1,-3,320,0],[1,0,32,0],[3,0,96,0],[4,0,96,32]];
 assert(JSON.stringify(R.map(({i,j,n,f})=>[i,j,n,f]))===JSON.stringify(expected),'endpoint pair census');
 const check=[];
 for(let q=2;q<=8;q++){
  let best=0;
  for(let a=0;a<q;a++)for(let b=0;b<q;b++){
   const h=r=>((a*r.i+b*r.j)%q+q)%q,bad=new Set(R.filter(r=>r.f).map(h));
   if(!bad.has(0))best=Math.max(best,R.filter(r=>!bad.has(h(r))).reduce((s,r)=>s+r.n,0));
  }check.push(best);
 }
 assert(check.join()==='0,448,0,768,800,800,800','checksum optimum');
 const bad=R.filter(r=>((r.i+2*r.j)%6+6)%6===4).map(r=>[r.i,r.j]);
 assert(JSON.stringify(bad)==='[[0,-4],[4,0]]','winning checksum');
 console.log({pairs:R,optimum:check});
}
checksumFixture();
