'use strict';
function assert(b,m){if(!b)throw Error(m);}
function prefix(N){
  const max=20*N, P=new Uint8Array(max);
  for(let p=2;p*p<max;p++)if(!P[p])for(let j=p*p;j<max;j+=p)P[j]=1;
  const a=new Uint16Array(N-1);let prev=2,k=0;
  for(let j=3;j<max&&k<N-1;j+=2)if(!P[j]){assert(j-prev<65536,'seed height overflow');a[k++]=j-prev;prev=j;}
  assert(k===N-1,'short sieve');
  let n=a.length,t=1,cap8=-1;
  while(n){
    assert(a[0]===1,'wall failure before handoff '+t);
    let M=0;for(let i=1;i<n;i++)if(a[i]>M)M=a[i];
    if(M<=8&&cap8<0)cap8=t;
    if(M<=6)return {t,cap8,p:prev,x:Uint8Array.from(a.subarray(1,n),v=>v/2)};
    for(let i=0;i<n-1;i++)a[i]=Math.abs(a[i]-a[i+1]);
    --n;++t;
  }
  throw Error('empty');
}
function clocks(x){
  const z=Uint8Array.from(x,v=>v&1),n=x.length,sep=new Uint8Array(n);
  for(let b=1;b<n;b*=2)for(let a=b;a<n;a+=2*b)for(let i=a,e=Math.min(a+b,n);i<e;++i)z[i]^=z[i-b];
  const p=new Int32Array(n),s=new Int32Array(n);
  for(let i=0,j=-1,k=-1;i<n;i++){
    if(z[i])j=i;
    if(x[i]===1||x[i]===2){k=i;sep[i]=1;}
    p[i]=j;s[i]=k;
    assert(j<0?x[i]===0:k>=i-j,'exact interval clock failure '+i);
  }
  return {z,sep,p,s};
}
function certificate(x,{z,sep,p,s}){
  const n=x.length,w=z.indexOf(1);
  if(w<0)return {initial:n,marks:[]};
  assert(sep.indexOf(1)===w,'first marks');
  let nodes=[{j:w,k:w,marks:[['odd',w],['separator',w]]}];
  while(true){
    const win=nodes.find(a=>a.j+a.k>=n-1);if(win)return {initial:w,marks:win.marks};
    const cand=[];
    for(const a of nodes){
      const b=a.j+a.k+1, J=p[b], K=s[b];
      if(J>a.j)cand.push({j:J,k:a.k,marks:[...a.marks,['odd',J]]});
      if(K>a.k)cand.push({j:a.j,k:K,marks:[...a.marks,['separator',K]]});
    }
    cand.sort((a,b)=>b.j-a.j||b.k-a.k);
    nodes=[];let k=-1;for(const a of cand)if(a.k>k){nodes.push(a);k=a.k;}
    assert(nodes.length>0,'no covering state');
  }
}
function verify(N){
  const {t,cap8,p:prime,x}=prefix(N),c=clocks(x), C=certificate(x,c);
  // Two negative reads (Pascal parity and separator flag) at each initial site.
  for(let i=0;i<C.initial;i++)assert(!c.z[i]&&!c.sep[i],'initial negative reads');
  const odds=new Set(C.marks.filter(([kind])=>kind==='odd').map(([,i])=>i));
  const seps=new Set(C.marks.filter(([kind])=>kind==='separator').map(([,i])=>i));
  let j=-1,k=-1;
  for(let i=0;i<x.length;i++){
    if(odds.has(i)){assert(c.z[i]===1,'wrong odd');j=i;}
    if(seps.has(i)){assert(c.sep[i]===1,'wrong separator');k=i;}
    assert(i<C.initial?!c.sep[i]:j>=0&&k>=i-j,'certificate failed independently');
  }
  let maxzero=0,run=0;for(const v of c.z){run=v?0:run+1;maxzero=Math.max(maxzero,run);}
  return {N,prime,cap8,t,initial:C.initial,total:2*C.initial+C.marks.length,floor:C.marks.length?C.initial+fibFloor(x.length,C.initial):2*C.initial,rawParityLeaves:rawLeaves(C.marks),maxzero,marks:C.marks};
}

function tiny(){
 let checked=0;
 for(let n=0;n<=5;n++){
  const size=4**n, universe=size-1;
  let unsafe=[],safe=[];
  for(let w=0;w<size;w++){
   const x=Uint8Array.from({length:n},(_,i)=>(w>>(2*i))&3);
   const q=Uint8Array.from(x,v=>v&1);
   for(let b=1;b<n;b*=2)for(let i=0;i<n;i++)if(i&b)q[i]^=q[i-b];
   let signature=0;
   for(let i=0;i<n;i++)signature|=(q[i]<<i)|((+(x[i]===1||x[i]===2))<<(n+i));
   let a=Array.from(x),ok=true;
   while(a.length){if(a[0]>=2){ok=false;break;}a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));}
   if(ok)safe.push({x,signature});else unsafe.push(signature);
  }
  for(const {x,signature} of safe){
   const bad=new Uint8Array(size);
   for(const u of unsafe)bad[universe^(u^signature)]=1;
   for(let b=1;b<size;b*=2)for(let i=0;i<size;i++)if(i&b)bad[i^b]|=bad[i];
   let best=2*n;
   for(let i=0;i<size;i++)if(!bad[i]){
    let k=0;for(let a=i;a;a&=a-1)++k;best=Math.min(best,k);
   }
   const c=certificate(x,clocks(x));assert(2*c.initial+c.marks.length===best,'exhaustive optimum');
   ++checked;
  }
 }
 return checked;
}
function rawLeaves(marks){
 const S=new Set();
 for(const [type,j] of marks)if(type==='odd')for(let i=j;;i=(i-1)&j){S.add(i);if(i===0)break;}
 return S.size;
}
function fibFloor(n,w){
 let i=1,a=0,b=1;
 while(b*(w+1)<n+1){[a,b]=[b,a+b];++i;}
 return w+i-1;
}

const out=[100,1000,10000,100000,1000000,2000000,4000000].map(verify);
assert(out.map(a=>a.total).join(',')==='18,17,21,27,31,38,39','prime fixture');
console.log(JSON.stringify({tiny:tiny(),out},null,2));
