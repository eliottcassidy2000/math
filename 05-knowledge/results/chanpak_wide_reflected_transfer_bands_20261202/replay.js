'use strict';
const B=j=>1n<<BigInt(j);
function F(u){let f=0n;for(;u;u>>=1n)if(!(u&1n))f+=(u>>1n)+(u>>1n&1n);return f;}
const P=u=>37n+71n*u+23n*(F(u)+(u&1n));
function rev(y,j){let z=0n;for(;j--;y>>=1n)z=2n*z+(y&1n);return z;}
const U=(x,y,j,c=12n)=>(16n*x+c+1n)*B(j)-1n-rev(y,j);
const box=(x,y,j)=>[12n,5n,10n,3n].map(c=>P(U(x,y,j,c)));

function wide(cap,R) {
 const hits=[]; let b=2,j=1;
 for(;1988*b<=cap;b*=2,j++){
 const L=Math.max(1,Math.ceil((1042*b-Math.abs(R)-23)/391));
 const U=Math.min(Math.floor((1598*b+Math.abs(R)+23)/345),Math.floor((cap/(71*b)-12)/16));
 if(L>U)continue;
 const f=Array.from({length:U+b+1},(_,i)=>Number(F(BigInt(i))));
 const revs=Array.from({length:b},(_,i)=>Number(rev(BigInt(i),j)));
 const h=(x,y)=>37+71*((16*x+13)*b-1-revs[y])+23*(f[x]+f[y]+16*x*y+12*(x+y)+11-Number(y>=b/2));
 for(let S=L+1;S<U+b;S++){
  const m=new Map;
  for(let x=Math.max(L,S-b+1);x<=Math.min(U+b-1,S);x++){
    const y=S-x,H=h(x,y),key=(S%2?0:x%2);
    const earlier=m.get((H-R)+','+key);
    if(earlier!==undefined&&H-R<=cap)for(const e of earlier)hits.push({h:H-R,x:e,y:S-e,j,q:x-e});
    if(x<=U&&y>0&&H<=cap){const id=H+','+key,prev=m.get(id)||[];prev.push(x);m.set(id,prev);}
  }
 }
 }
 return hits.sort((a,b)=>a.h-b.h);
}

const check=(x,m)=>{if(!x)throw Error(m);};
const cap=1000000001;
for(const [R,expected] of [[2,18525947],[4672,66464849],[-58,22366495]]){
 const all=wide(cap,R);check(all[0].h===expected,'least start mismatch');
 for(const {h,x,y,j,q} of all){
  const a=box(BigInt(x),BigInt(y),j),b=box(BigInt(x+q),BigInt(y-q),j);
  check(a[0]===BigInt(h)&&b.every((v,i)=>v-a[i]===BigInt(R)),'exact shifted cube');
  check((x+y)%2===1||q%2===0,'held guards');
 }
 if(R===4672)check(!all.some(v=>v.h===999995329),'earlier billion-scale pair absent');
 console.log(JSON.stringify({R,total:all.length,first:all[0]}));
}
check(!wide(cap,-4672).some(v=>v.h===1000000001),'reverse of earlier billion-scale pair absent');
