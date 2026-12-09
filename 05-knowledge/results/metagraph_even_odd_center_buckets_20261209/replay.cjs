'use strict';
const R=n=>Array.from({length:n},(_,i)=>i);
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
const E=n=>R(n).flatMap(i=>R(n).filter(j=>j>i+1).map(j=>[i,j]));
const idx=(n,i,j)=>E(n).findIndex(([a,b])=>a===i&&b===j);
const tog=x=>x?(1<<x)-1:0;
function reflect(n,x){return E(n).reduce((v,[a,b],i)=>v|((x>>i&1)<<idx(n,n-1-b,n-1-a)),0);}
function tiling(n,x){
 let A=R(n).map(i=>i+1<n?1<<(i+1):0);
 E(n).forEach(([a,b],i)=>{if(x>>i&1)A[b]|=1<<a;else A[a]|=1<<b;});
 return A;
}
function deleteSite(A,i){let V=R(A.length).filter(j=>j!==i);return V.map(j=>V.reduce((s,k,l)=>s|((A[j]>>k&1)<<l),0));}
function mask(A){return E(A.length).reduce((s,[i,j],k)=>s|((A[j]>>i&1)<<k),0);}
function pop(a){let w=0;for(;a;a&=a-1)w++;return w;}
function profile(A){
 const n=A.length,N=1<<n,H=new Int32Array(N),D=new Int32Array(N*n);H[0]=1;
 for(let s=1;s<N;s++)for(let j=0;j<n;j++)if(s>>j&1){
  let u=s^(1<<j),v=0;if(!u)v=1;
  else for(let z=u&A[j];z;z&=z-1)v+=D[u*n+31-Math.clz32(z&-z)];
  D[s*n+j]=v;H[s]+=v;
 }
 const W=new Int32Array(N);
 for(let s=0;s<N;s++)for(let a=s;;a=(a-1)&s){W[s]+=H[a]*H[s^a];if(!a)break;}
 return [H[N-1],W[N-1],H.reduce((z,u,s)=>z+u*W[(N-1)^s],0)];
}
function isos(A,B){
 const n=A.length,ra=A.map(pop),rb=B.map(pop),p=[];let count=0;
 function f(U){
  const i=p.length;if(!U){count++;return;}
  for(let z=U;z;z&=z-1){let j=31-Math.clz32(z&-z);
   if(ra[i]===rb[j]&&p.every((x,k)=>(A[i]>>k&1)===(B[j]>>x&1))){p.push(j);f(U^(1<<j));p.pop();}
  }
 }f((1<<n)-1);return count;
}
const op=A=>A.map((r,i)=>((1<<A.length)-1)^r^(1<<i));
const sum=(h,...x)=>{let k=x.join(',');h[k]=(h[k]||0)+1;};
function hist(A){let c={};for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
 const B=A.slice();B[i]^=1<<j;B[j]^=1<<i;sum(c,profile(B)[0]);
}return JSON.stringify(c);}
const sorted=o=>JSON.stringify(Object.entries(o).sort());
for(let n of [5,7]){
 const c=(n-1)/2,m=E(n).length,e=idx(n,c-1,c+1),N=1<<m,F=new Map();
 for(let x=0;x<N;x++)if(!(x>>e&1)){
  const child=mask(deleteSite(tiling(n,x),c));
  let v=F.get(child)||[0,0];v[0]++;if(reflect(n,x)===x)v[1]++;F.set(child,v);
  eq(mask(deleteSite(tiling(n,x^tog(m)^(1<<e)),c)),child^tog(E(n-1).length));
  eq(mask(deleteSite(tiling(n,reflect(n,x)),c)),reflect(n-1,child));
 }
 eq(F.size,1<<E(n-1).length);
 for(const [child,v] of F)eq(v,[1<<(n-3),child===reflect(n-1,child)?1<<((n-3)/2):0]);
}
for(let n of [4,6,8]){
 const a=n/2-1,b=a+1,m=E(n).length,e=idx(n,a-1,b),f=idx(n,a,b+1),d=n-4;
 const domain=(1<<e)|(1<<f), all=tog(m), evenOpen=1<<(m-2);
 // Expand compact open-face bits into the two-bridge fixed mask.
 const z=R(m).filter(i=>i!==e&&i!==f);
 const expand=x=>z.reduce((s,j,i)=>s|((x>>i&1)<<j),0);
 const seen=n<=6?new Set():null, tests=n<=6?evenOpen:8192;
 const childE=E(n-1),sp=childE.map(([i,j],k)=>i===a||j===a?k:-1).filter(k=>k>=0),spMask=sp.reduce((s,i)=>s|1<<i,0);
 const direct={},blue={},transition={},outerData=new Map(),countCache=new Map();
 const classify=x=>{if(!countCache.has(x))countCache.set(x,profile(tiling(n-1,x))[0]);return countCache.get(x);};
 const drop=x=>{let A=tiling(n,x);return [mask(deleteSite(A,a)),mask(deleteSite(A,b))];};
 let fixed=0,fixchild=0;
 for(let i=0;i<tests;i++){
  const x=expand(n<=6?i:(i*27749)%evenOpen), [u,v]=drop(x);
  eq(u&~spMask,v&~spMask);
  if(seen)seen.add(u+','+v);
  eq(drop(reflect(n,x)),[reflect(n-1,v),reflect(n-1,u)]);
  eq(drop(x^all^domain),[u^tog(childE.length),v^tog(childE.length)]);
  eq(reflect(n,x)===x,v===reflect(n-1,u));
  if(reflect(n,x)===x){fixed++;if(reflect(n-1,u)===u)fixchild++;}
  if(n===6){
   let U=classify(u),V=classify(v);sum(direct,U,V);
   if(reflect(n,x)===x)sum(blue,U,V);
   for(const j of z){const [w,y]=drop(x^(1<<j));sum(transition,U,V,classify(w),classify(y));}
   const O=u&~spMask,S=u&spMask;
   if(!outerData.has(O))outerData.set(O,new Map());outerData.get(O).set(S,U);
  }
 }
 if(seen){eq(seen.size,evenOpen);eq(fixed,1<<(Math.floor((n-1)**2/4)-1));eq(fixchild*(1<<(d/2)),fixed);}
 if(n===6){
   const gram={},tensor={};
   for(const [O,data] of outerData)for(const [s,U] of data)for(const [t,V] of data){
    sum(gram,U,V);
    for(const j of sp){
     sum(tensor,U,V,data.get(s^(1<<j)),V);sum(tensor,U,V,U,data.get(t^(1<<j)));
    }
    for(let j=0;j<childE.length;j++)if(!(spMask>>j&1)){
     const B=outerData.get(O^(1<<j));sum(tensor,U,V,B.get(s),B.get(t));
    }
   }
   eq(sorted(gram),sorted(direct));eq(sorted(tensor),sorted(transition));
   eq([gram['13,15'],gram['15,13']],[12,12]);eq(Object.keys(blue).every(k=>{const [a,b]=k.split(',');return a===b;}),true);
   const K=[1,3,5,9,11,13,15],A=K.map(x=>K.map(y=>BigInt(gram[x+','+y]??0)));let p=1n;
   for(let k=0;k<A.length-1;k++){let d=A[k][k];for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++)A[i][j]=(d*A[i][j]-A[i][k]*A[k][j])/p;p=d;}
   eq(String(A.at(-1).at(-1)),'75264');
   const [u,v]=drop(258);eq([u,v],[1,32]);eq(reflect(n,258),258);
   eq(isos(tiling(5,u),tiling(5,v)),0);eq(isos(op(tiling(5,u)),tiling(5,v))>0,true);
   eq(drop(1).map(classify),[1,3]);
 }
}
const A=tiling(5,5),B=tiling(5,17);eq(isos(A,B)>0,true);
eq([profile(deleteSite(A,2))[0],profile(deleteSite(B,2))[0]],[5,3]);

const witnesses=[[5,[9,84,411,"11233"],[0,[14,28,24,16,1]],[1,[10,28,25,16,1]],"{\"1\":1,\"5\":2,\"9\":4,\"11\":2,\"15\":1}","{\"3\":2,\"5\":2,\"9\":2,\"11\":1,\"13\":3}",[1,1]],[6,[17,224,1449,"112344"],[0,[30,60,56,48,32,1]],[11,[18,52,57,51,32,1]],"{\"1\":1,\"9\":2,\"15\":2,\"17\":3,\"19\":2,\"23\":2,\"27\":2,\"37\":1}","{\"5\":2,\"9\":3,\"15\":2,\"23\":4,\"29\":4}",[1,1]],[7,[27,564,5001,"1123455"],[1,[58,124,121,112,96,64,1]],[23,[34,116,121,115,97,64,1]],"{\"3\":1,\"9\":1,\"15\":1,\"17\":1,\"25\":1,\"27\":3,\"31\":1,\"33\":2,\"35\":1,\"37\":1,\"41\":1,\"45\":1,\"49\":2,\"51\":1,\"55\":1,\"71\":1,\"73\":1}","{\"9\":3,\"15\":2,\"27\":2,\"29\":2,\"35\":2,\"41\":2,\"43\":4,\"65\":4}",[1,1]]];

for(const [n,s,aa,bb,ha,hb] of witnesses){
 const A=aa[1],B=bb[1], [h,q,r]=s;
 for(const W of [A,B]){
   eq([...profile(W),W.map(pop).sort().join('')],s);
   eq(isos(W,W),1);
   eq((r-3**n*h)%16===0,true);
 }
 eq(isos(A,B),0);eq(isos(op(A),B),0);eq(hist(A),ha);eq(hist(B),hb);
}

for(let n=3;n<=7;n++){
 const m=E(n+2).length, old=E(n+2).map(([i,j],k)=>i>0&&j<n+1?k:-1).filter(k=>k>=0);
 const rim=R(m).filter(i=>!old.includes(i));eq(rim.length,2*n-1);
 eq(rim.filter(i=>reflect(n+2,1<<i)===(1<<i)).length,1);
 for(let x of [0,1,7,tog(m)]){
  const restrict=y=>old.reduce((s,j,k)=>s|((y>>j&1)<<k),0);
  eq(restrict(x^tog(m)),restrict(x)^tog(E(n).length));
  eq(restrict(reflect(n+2,x)),reflect(n,restrict(x)));
 }
}
console.log('Center maps, parity witnesses, Gram and tensor ledger passed.');
