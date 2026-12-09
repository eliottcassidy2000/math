"use strict";
const assert=(x)=>{if(!x)throw Error("certificate failed");};

const key=(x,y,z)=>(x*3+y)*2+z; // x bad first tail, y middle empty/good/bad, z last occupied
const moves=Array.from({length:4},(_,c)=>Array.from({length:12},(_,i)=>{
 let a=c&1,b=c>>1,x=i>=6?1:0,y=(i>>1)%3,z=i&1;
 let v=[key(a,y,z)];
 if(y||a)v.push(key(x,b?2:1,z));
 if(z||b)v.push(key(x,y,1));return v;
}));
const fast=[(function(u,v){v[0]=u[0]+u[6];v[1]=u[1]+u[1]+u[7];v[2]=u[2]+u[2]+u[4]+u[8];v[3]=u[3]+u[3]+u[3]+u[5]+u[9];v[4]=u[4]+u[10];v[5]=u[5]+u[5]+u[11];v[6]=0;v[7]=u[7];v[8]=u[8]+u[10];v[9]=u[9]+u[9]+u[11];v[10]=0;v[11]=u[11];}),(function(u,v){v[0]=0;v[1]=u[1];v[2]=u[0]+u[2]+u[4];v[3]=u[1]+u[3]+u[3]+u[5];v[4]=0;v[5]=u[5];v[6]=u[0]+u[6];v[7]=u[1]+u[7]+u[7];v[8]=u[2]+u[6]+u[8]+u[8]+u[10];v[9]=u[3]+u[7]+u[9]+u[9]+u[9]+u[11];v[10]=u[4]+u[10];v[11]=u[5]+u[11]+u[11];}),(function(u,v){v[0]=u[0]+u[6];v[1]=u[0]+u[1]+u[1]+u[7];v[2]=u[2]+u[8];v[3]=u[2]+u[3]+u[3]+u[9];v[4]=u[2]+u[4]+u[4]+u[10];v[5]=u[3]+u[4]+u[5]+u[5]+u[5]+u[11];v[6]=0;v[7]=u[6]+u[7];v[8]=0;v[9]=u[8]+u[9];v[10]=u[8]+u[10];v[11]=u[9]+u[10]+u[11]+u[11];}),(function(u,v){v[0]=0;v[1]=u[0]+u[1];v[2]=0;v[3]=u[2]+u[3];v[4]=u[0]+u[2]+u[4];v[5]=u[1]+u[3]+u[4]+u[5]+u[5];v[6]=u[0]+u[6];v[7]=u[1]+u[6]+u[7]+u[7];v[8]=u[2]+u[8];v[9]=u[3]+u[8]+u[9]+u[9];v[10]=u[4]+u[6]+u[8]+u[10]+u[10];v[11]=u[5]+u[7]+u[9]+u[10]+u[11]+u[11]+u[11];})]; function step(u,v,c){fast[c](u,v);}
function read(u,v){return u[0]+u[1]+u[2]+u[3]+v[2]+v[3];}
function calc(w){let u=Array.from({length:2},()=>new Float64Array(12)),v=Array.from({length:2},()=>new Float64Array(12));u[0][0]=u[1][0]=1;for(const c of w){step(u[0],v[0],c);step(u[1],v[1],((c&1)<<1)|(c>>1));[u,v]=[v,u]}return read(u[0],u[1]);}
function construct(w){
 let n=w.length+2,m=w.length,R=Array(n).fill(0);R[m]=1<<(m+1);
 for(let i=0;i<m;i++){
  for(let j=i+1;j<m;j++)R[i]|=1<<j;
  for(let j=0;j<2;j++)if(w[i]&(1<<j))R[m+j]|=1<<i;else R[i]|=1<<(m+j);
 }
 return R;
}
function strong(R){
 let n=R.length,F=(1<<n)-1,a=1,b=1;
 for(let ia=0;ia<n;ia++){let x=a,y=b;for(let i=0;i<n;i++){if(a&(1<<i))x|=R[i];if(R[i]&b)y|=1<<i;}if(x===a&&y===b)break;[a,b]=[x,y];}
 return a===F&&b===F;
}
function count(R){const n=R.length,M=1<<n,F=M-1,d=new Float64Array(n*M);
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let m=1;m<M;m++)for(let i=0;i<n;i++){const w=d[m*n+i];if(w)for(let a=R[i]&~m;a;a&=a-1){let b=a&-a;d[(m|b)*n+31-Math.clz32(b)]+=w;}}
 let h=0;for(let i=0;i<n;i++)h+=d[F*n+i];return h;
}
function scan(L){
 const states=Array.from({length:L+1},()=>[new Float64Array(12),new Float64Array(12)]);
 const seen=new Map(), w=[];states[0][0][0]=states[0][1][0]=1;
 function rec(i,k){const [u,v]=states[i];if(i===L){let h=read(u,v);if(!seen.has(h)&&strong(construct(w)))seen.set(h,k);return}
  const [x,y]=states[i+1];for(let c=0;c<4;c++){w[i]=c;step(u,x,c);step(v,y,((c&1)<<1)|(c>>1)); rec(i+1,4*k+c);}}
 rec(0,0);return seen;
}
function band(S){let a=Array.from(S instanceof Map?S.keys():S).sort((a,b)=>a-b),best=[0,0],l=a[0],p=l;for(const x of a){if(x===p)continue;if(x===p+2){p=x;continue}if(p-l>best[1]-best[0])best=[l,p];l=p=x}return p-l>best[1]-best[0]?[l,p]:best}

const flip=(c)=>((c&1)<<1)|(c>>1);
const adv=(v,c)=>{
 let r=Array(24).fill(0n);
 for(let i=0;i<24;i++)for(const j of moves[i<12?c:flip(c)][i%12])r[j+(i<12?0:12)]+=v[i];return r;
};
const dual=(v,c)=>Array.from({length:24},(_,i)=>moves[i<12?c:flip(c)][i%12].reduce((s,j)=>s+v[j+(i<12?0:12)],0n));
const init=Array.from({length:24},(_,i)=>+(i===0||i===12)).map(BigInt);
const test=Array.from({length:24},(_,i)=>+(i<4||i===14||i===15)).map(BigInt);
const dot=(v,w)=>v.reduce((s,x,i)=>s+x*w[i],0n);
const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a<0n?-a:a};
function basis(){
 let piv=[], raw=[];
 function add(x){
  let v=x.slice();
  for(const [p,w] of piv)if(v[p]){
   let a=w[p],b=v[p];v=v.map((x,i)=>a*x-b*w[i]);let g=v.reduce(gcd,0n);if(g>1n)v=v.map(x=>x/g);
  }
  let i=v.findIndex(x=>x);if(i<0)return false;piv.push([i,v]);raw.push(x);return true;
 }
 return {add,raw};
}
function close(v,step){let B=basis();B.add(v);for(let i=0;i<B.raw.length;i++)for(let c=0;c<4;c++)B.add(step(B.raw[i],c));return B.raw}
const reach=close(init,adv),obs=close(test,dual),P=basis();for(const r of reach)P.add(obs.map(o=>dot(r,o)));

function strongCounts(n){
 let R=Array(n).fill(0), E=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   if(j===i+1)R[i]|=1<<j;else if(i===0&&j===n-1)R[j]|=1<<i;else E.push([i,j]);
 }
 let S=new Set();
 for(let m=0;m<1<<E.length;m++){let T=R.slice();E.forEach(([i,j],k)=>{if(m>>k&1)T[j]|=1<<i;else T[i]|=1<<j;});S.add(count(T));}
 return S;
}

function Hhub(w,m){
 let h=1n,p=0n,prev=0;
 for(const b of w){if(!b)h=(h+p+BigInt(prev))%m;p=(2n*p+BigInt(b))%m;prev=b;}
 return h;
}
function hubWitness(M,target){
 if(target%2!==1)throw Error("target must be odd");
 let U=M,a=0;while(U%2===0){a++;U/=2;}
 let r=1;if(U>1){let p=2%U;while(p!==1){p=(2*p)%U;r++;}}
 const buf=Math.max(1,a);r*=Math.max(1,Math.ceil(a/r));
 const kd=a?2**(a-1)-1:0, ku=U-1;
 const Z=Array(buf).fill(0),O=Array(buf).fill(1);
 const d=(on)=>[...Z,...(on?[1,0]:[0,1]),...O];
 const o=(on)=>[...Z,on?1:0,...Array(r-1).fill(0),on?0:1,...O];
 function w(D,O){return [1,...Array.from({length:kd},(_,i)=>d(i<D)).flat(),...Array.from({length:ku},(_,i)=>o(i<O)).flat(),0];}
 const m=BigInt(M), modulusA=a?2**(a-1):1;
 const baseline=Number(Hhub(w(0,0),m));
 const rem=(x,p)=>(x%p+p)%p;
 const D=a?rem((target-baseline)/2,modulusA):0;
 const next=Number(Hhub(w(D,0),m));
 return w(D,rem(target-next,U));
}

function ledger(R){
 const n=R.length,M=1<<n,F=M-1,h=new Float64Array(M),L=Array(n).fill(0),Lm=L.slice(),Q=L.slice(),Qm=L.slice(),W=Array.from({length:n},()=>L.slice());
 h[0]=1;
 function walk(s,i,m){
  h[m]++;for(let u=R[i]&~m;u;u&=u-1){const b=u&-u;walk(s,31-Math.clz32(b),m|b);}
 }
 for(let i=0;i<n;i++)walk(i,i,1<<i);
 function probe(s,i,m,sign){
  const c=h[F^m];L[s]+=c;Lm[s]+=sign*c;Q[i]+=c;Qm[i]+=sign*c;
  if(sign===1)W[s][i]+=c;
  for(let u=R[i]&~m;u;u&=u-1){const b=u&-u;probe(s,31-Math.clz32(b),m|b,-sign);}
 }
 for(let i=0;i<n;i++)probe(i,i,1<<i,-1);
 const G=h[F]+L.reduce((a,b)=>a+b,0), ret=[];
 for(let x=0;x<M;x++){
  let l=0,lm=0,r=0,rm=0,d=0;
  for(let i=0;i<n;i++)if(x>>i&1){l+=L[i];lm+=Lm[i];for(let j=0;j<n;j++)if(!(x>>j&1))d+=W[i][j];}
  else{r+=Q[i];rm+=Qm[i];}
  ret.push([h[F],G,l,r,lm,rm,d]);
 }
 return ret;
}
function coreScan(N){
 let groups=new Map(),R=Array(N).fill(0),edges=[];for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(j===i+1)R[i]|=1<<j;else edges.push([i,j]);
 for(let x=0;x<1<<edges.length;x++){
  let T=R.slice();edges.forEach(([i,j],k)=>{if(x>>k&1)T[j]|=1<<i;else T[i]|=1<<j});
  let profiles=ledger(T);for(let i=0;i<profiles.length;i++){const row=profiles[i],k=row.slice(0,-1).join(),d=row.at(-1);
   if(!groups.has(k))groups.set(k,new Map());const m=groups.get(k);if(!m.has(d))m.set(d,[T,i]);}
 }
 let top=[];for(const [k,g] of groups)if(g.size>1)top.push([k,[...g]]);
 return top.sort((a,b)=>b[1].length-a[1].length||Number(a[0].split(",")[0])-Number(b[0].split(",")[0]));
}

assert(reach.length===20&&obs.length===20&&P.raw.length===17);
const A=[3,0,1,0,1,3], B=[1,3,0,0,1,3];
assert(calc(A)===51&&calc(B)===51&&[0,1,2,3].every(x=>calc([...A,x])===calc([...B,x])));
assert(calc([...A,0,0])===1543&&calc([...B,0,0])===1581);
const ss=Array.from({length:5},(_,k)=>strongCounts(k+3));
for(let q=23;q<=43;q+=2)assert(ss.flatMap((v,k)=>v.has(q)?[k+3]:[]).join()===(q===23?"6":[35,39].includes(q)?"7":"6,7"));
for(let m=1;m<=90;m++)for(let q=1;q<2*m;q+=2)assert(Hhub(hubWitness(m,q),BigInt(m))===BigInt(q%m));
const U1=[14,12,56,48,35,3],U2=[14,20,40,50,37,3];
const c1=ledger(U1),c2=ledger(U2);
const dat=[c1[3],c1[6],c1[9],c2[3],c2[12]];
assert(dat.every(s=>s.slice(0,-1).join()==="45,432,129,258,-15,-30"));
assert(dat.map(s=>s.at(-1)).join()==="46,43,47,45,42");
for(let n=0;n<5;n++)for(let j=0;j<5;j++){
 const a=n<3?U1:U2,b=j<3?U1:U2,ms=[3,6,9,3,12],R=Array(13).fill(0);
 for(let i=0;i<6;i++){R[i]=a[i]|(63<<6);R[i+6]=b[i]<<6;
   if(ms[n]>>i&1)R[12]|=1<<i;else R[i]|=1<<12;
   if(ms[j]>>i&1)R[12]|=1<<(6+i);else R[i+6]|=1<<12;
 }
 const pred=45*45+2*45*(dat[n][6]+dat[j][6])+129*258+(-15)*(-30);
 assert(strong(R)&&count(R)===pred);
}
function word(k,L){return Array.from({length:L},(_,i)=>(k>>>(2*(L-i-1)))&3);}
for(let w=0;w<1024;w++){const a=word(w,5);assert(count(construct(a))===calc(a));}

function replay(target,cap){
 const U=new Set(), result=[];
 for(let L=1;L<=cap-2;L++){
   const S=scan(L);
   if(target!=null&&S.has(target)){
      const a=word(S.get(target),L),rows=construct(a);
      assert(count(rows)===target&&strong(rows));
      return {target,order:L+2,word:a.join(""),outgoingRowMasks:rows};
   }
   let max=0;for(const h of S.keys()){U.add(h);if(h>max)max=h;}
   let end=21;while(U.has(end+2))end+=2;
   result.push([L+2,S.size,max,band(S),end]);
 }
 if(target!=null)return {target,certified:false,cap};
 assert(result[10][4]===77531);
 if(cap===14)assert(result[11][4]===230519&&result[11][1]===199341);
 return result;
}

const arg=process.argv[2];
console.log(JSON.stringify(replay(arg&&arg!=="--quick"?Number(arg):null,arg==="--quick"?13:14),null,2));
