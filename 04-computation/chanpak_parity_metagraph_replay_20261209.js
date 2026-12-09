"use strict";
const assert=x=>{if(!x)throw Error("certificate failed");};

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

function sector(v,step,par){
 const B=basis();if(par)for(let c=0;c<4;c++)B.add(step(v,c));else B.add(v);
 for(let i=0;i<B.raw.length;i++)for(let a=0;a<4;a++)for(let b=0;b<4;b++)B.add(step(step(B.raw[i],a),b));
 return B.raw;
}
let out=[];
for(let p=0;p<2;p++)for(let q=0;q<2;q++){
 const R=sector(adv(init,3),adv,p),O=sector(dual(test,0),dual,q),B=basis();
 for(const a of R)B.add(O.map(o=>dot(a,o)));
 out.push([p,q,R.length,O.length,B.raw.length]);
}

function del(R,k){const n=R.length,A=[];for(let i=0;i<n;i++)if(i!==k){const low=(1<<k)-1;A.push((R[i]&low)|((R[i]>>>(k+1))<<k));}return A;}
function rev(R,i,j){let r=R.slice();r[i]^=1<<j;r[j]^=1<<i;return r;}
function cycleDeck(n,act){
 let R=Array(n).fill(0),E=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  if(j===i+1)R[i]|=1<<j;else if(i===0&&j===n-1)R[j]|=1<<i;else E.push([i,j]);}
 for(let m=0;m<1<<E.length;m++){let T=R.slice();E.forEach(([i,j],k)=>{if(m>>k&1)T[j]|=1<<i;else T[i]|=1<<j;});act(T);}
}
function analyze7(){
 const same=[25,27,29,31,33,37,41,43], bridges={}, W={};
 cycleDeck(7,T=>{
  let H=count(T);if(!same.includes(H))return;
  const deck=T.map((_,k)=>count(del(T,k))).sort((x,y)=>x-y);
  W[H]??={};W[H][deck.join()]=T;
  if(bridges[H])return;
  for(let k=0;k<7;k++){const A=del(T,k),z=count(A);
   for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){let B=rev(A,i,j);if(count(B)===H&&strong(B)){bridges[H]={T,k,z,i,j,B};return;}}
  }
 });
 return {bridges,deck:[25,27,29].map(q=>[q,Object.keys(W[q]).length,Object.entries(W[q]).slice(0,3)])};
}

function allH(R){
 const n=R.length,M=1<<n,d=new Uint32Array(M*n),out=new Uint32Array(M);out[0]=1;
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let m=1;m<M;m++)for(let i=0;i<n;i++){let w=d[m*n+i];if(w){out[m]+=w;for(let a=R[i]&~m;a;a&=a-1){let b=a&-a;d[(m|b)*n+31-Math.clz32(b)]+=w;}}}
 return out;
}
function summarize(R){
 const H=allH(R),n=R.length,F=(1<<n)-1,B=Array(n+1).fill(0);
 const pop=x=>{let sum=0;for(;x;x&=x-1)sum++;return sum};
 for(let i=0;i<=F;i++)B[pop(i)]+=H[i];
 const V=Array.from({length:n},(_,i)=>H[F^(1<<i)]),C=V.slice().sort((a,b)=>a-b),P=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)P.push([Math.min(V[i],V[j]),Math.max(V[i],V[j]),H[F^(1<<i)^(1<<j)]].join("."));
 return [B,C,P.sort()];
}
function hidden(){
 let M=new Map(),N=new Map(),p=null,q=null;
 cycleDeck(7,T=>{const [a,b,c]=summarize(T),k=a.join();
 let x=M.get(k);if(!p&&x&&x[0]!==b.join())p=[x[1],T,a,x[0],b];
 else if(!x)M.set(k,[b.join(),T]);
 const l=k+"|"+b.join();let y=N.get(l);if(!q&&y&&y[0]!==c.join())q=[y[1],T,a,b,[y[0],c.join()]];
 else if(!y)N.set(l,[c.join(),T]);
 });
 return {p,q};
}
function bridge41(){
 let ans=null;
 cycleDeck(7,T=>{if(ans||count(T)!==41)return;for(let k=0;k<7;k++){let A=del(T,k),z=count(A),E=[];
   for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E.push([i,j]);
   for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){let V=rev(A,...E[i]),B=rev(V,...E[j]);if(count(B)===41&&strong(B)){ans={T,k,z,E:[E[i],E[j]],mid:count(V),B};return;}}
  }});
 return ans;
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

function Hhub(w,m){
 let h=1n,p=0n,prev=0;
 for(const b of w){if(!b)h=(h+p+BigInt(prev))%m;p=(2n*p+BigInt(b))%m;prev=b;}
 return h;
}
function hubWitness(M,target,extra=0){
 if(target%2!==1)throw Error("target must be odd");
 let U=M,a=0;while(U%2===0){a++;U/=2;}
 let r=1;if(U>1){let p=2%U;while(p!==1){p=(2*p)%U;r++;}}
 const buf=Math.max(1,a);r*=Math.max(1,Math.ceil(a/r));
 const kd=a?2**(a-1)-1:0, ku=U-1;
 const Z=Array(buf).fill(0),O=Array(buf).fill(1);
 const d=(on)=>[...Z,...(on?[1,0]:[0,1]),...O];
 const o=(on)=>[...Z,on?1:0,...Array(r-1).fill(0),on?0:1,...O];
 function w(D,O){return [1,...Array(extra).fill(0),...Array.from({length:kd},(_,i)=>d(i<D)).flat(),...Array.from({length:ku},(_,i)=>o(i<O)).flat(),0];}
 const m=BigInt(M), modulusA=a?2**(a-1):1;
 const baseline=Number(Hhub(w(0,0),m));
 const rem=(x,p)=>(x%p+p)%p;
 const D=a?rem((target-baseline)/2,modulusA):0;
 const next=Number(Hhub(w(D,0),m));
 return w(D,rem(target-next,U));
}

assert(out.length===4&&out.every(r=>r.slice(2).join()==="20,20,17"));
const A=[10,116,121,114,97,65,1], B=[18,108,121,113,98,65,1];
const [ta,va]=summarize(A),[tb,vb]=summarize(B);
assert(strong(A)&&strong(B)&&ta.join()==="1,7,21,51,99,145,127,49"&&tb.join()===ta.join());
assert(va.join()==="3,9,17,23,25,25,25"&&vb.join()==="5,5,17,25,25,25,25");
assert(strong(del(A,2))&&count(del(A,2))===23);
const b7=analyze7().bridges;assert(Object.keys(b7).join()==="25,27,29,31,33,37,43");
const two=bridge41();assert(two.mid===33&&count(two.B)===41&&two.k===1);
function append(T,k){
 const n=T.length,h=n-1,U=T.slice();for(let i=0;i<n-1;i++)for(let j=n;j<n+k;j++)U[i]|=1<<j;
 for(let j=n;j<n+k;j++){let r=1<<h;for(let l=j+1;l<n+k;l++)r|=1<<l;U.push(r);}
 return U;
}
for(const [H,plus,minus,T0,T1] of [
 [27,24,0,[30,52,56,50,32,1],[58,124,121,112,96,64,1]],
 [29,30,0,[54,28,24,49,32,6],[118,124,120,49,32,64,24]],
 [31,74,-12,[14,20,24,50,1,23],[82,124,121,49,32,1,56]]
])for(const T of [T0,T1]){
 const c=T.length-1,K=(1<<c)-1,a=ledger(T.slice(0,-1).map(r=>r&K))[T[c]];
 assert(strong(T)&&count(T)===H&&a[2]===plus&&a[4]===minus);
 for(let k=1;k<=4;k++){const U=append(T,k);assert(strong(U)&&count(U)===H+((1<<k)-1)*plus-minus);}
}
for(let m=1;m<=50;m++)for(let q=1;q<2*m;q+=2)for(let k=0;k<=2;k++){
 const w=hubWitness(m,q,k);assert(w.length===hubWitness(m,1,0).length+k&&w[0]===1&&w.at(-1)===0);
 assert(Hhub(w,BigInt(m))===BigInt(q%m));
}
function scanParity(){
 const E=new Set(),O=new Set();
 for(let L=1;L<=12;L++)for(const q of scan(L).keys())(L%2?O:E).add(q);
 const counts=[295,24105,77531,230519].map(max=>{
  let a=[0,0,0,0];
  for(let q=23;q<=max;q+=2){const e=E.has(q),o=O.has(q);a[e?(o?0:1):(o?2:3)]++;}
  return a;
 });
 assert(counts.join()==="127,5,5,0,12032,5,5,0,38745,5,5,0,63094,52150,5,0");
 const ev=[],od=[];
 for(let q=23;q<=77531;q+=2){if(E.has(q)&&!O.has(q))ev.push(q);if(O.has(q)&&!E.has(q))od.push(q);}
 assert(ev.join()==="23,61,63,199,231"&&od.join()==="35,39,47,55,67");
 assert(band(new Set([...E].filter(q=>O.has(q)))).join()==="233,77531");
 return counts;
}

if(process.argv.includes("--full"))console.log(scanParity());
console.log("Parity metagraph certificates passed.");
