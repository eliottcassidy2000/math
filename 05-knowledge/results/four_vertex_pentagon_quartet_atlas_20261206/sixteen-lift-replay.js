"use strict";
const mk=(m)=>Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?0:i>j?1-arc(j,i,m):arc(i,j,m)));
function arc(i,j,m){const k=["02","03","13"].indexOf(""+i+j);return k<0?1:1-((m>>k)&1);}
const make=(q,bs)=>{
 const blocks=bs.map(m=>typeof m==="number"?mk(m):m), nodes=blocks.flatMap((a,i)=>a.map((x,j)=>[i,j]));
 return nodes.map(([i,u])=>nodes.map(([j,v])=>i===j?blocks[i][u][v]:q[i][j]));
};
const blue=a=>a.map((b,i)=>b.map((x,j)=>i===j||Math.abs(i-j)===1?x:1-x));
function dp(a){
 const n=a.length,lim=1<<n,D=new Float64Array(n*lim);
 for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let s=1;s<lim;s++)for(let i=0;i<n;i++)if((s>>i&1)&&D[s*n+i])for(let j=0;j<n;j++)if(!(s>>j&1)&&a[i][j])D[(s|1<<j)*n+j]+=D[s*n+i];
 return D.slice(-n).reduce((s,x)=>s+x,0);
}
function os(a){return a.map(R=>R.reduce((m,x,i)=>m|x<<i,0));}
function prime(a){
 const N=a.length,F=(1<<N)-1,R=os(a);
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
  let s=1<<i|1<<j,piv=R[i],L=1<<j;
  while(L&&s!==F){const e=L&-L;L^=e;const k=31-Math.clz32(e),newBits=(R[k]^piv)&~s;s|=newBits;L|=newBits;}
  if(s!==F)return false;
 }
 return true;
}
const perms=(k)=>k<1?[[]]:perms(k-1).flatMap(s=>Array.from({length:k},(_,i)=>[...s.slice(0,i),k-1,...s.slice(i)]));
const count4=m=>perms(4).filter(w=>w.slice(1).every((j,i)=>mk(m)[w[i]][j])).length;
const H4=Array.from({length:8},(_,i)=>count4(i));
const S=2, TT=0;
let examples=[];
for(const Q of [TT,1,S,7]){
 const a=make(mk(Q),[S,S,S,S]), b=blue(a);
 examples.push({Q,H:dp(a),B:dp(b),prime:prime(b)});
}
globalThis.s16res={H4,examples};

const choose=(n,k)=>k<0||k>n?0:k===0?1:((n-k+1)*choose(n,k-1))/k;
const q=h=>[0,h,12+2*h,36,24], Q=(v,r)=>v[r]??0;
const slot=(h,r)=>q(h).reduce((z,v,k)=>z+choose(r,k)*v,0);
const join=(b,c)=>Array.from({length:6},(_,k)=>Array.from({length:k+1},(_,i)=>i).reduce((x,i)=>x+(-1)**(k-i)*choose(k,i)*slot(b,i)*slot(c,i),0));
function cycle(qs){let R=0;
 for(let r=1;r<=4;r++)for(let mask=0;mask<7;mask++){
  const terms=qs.map((v,i)=>Q(v,r+(mask>>i&1)));
  R+=(mask?1:3)*terms.reduce((a,b)=>a*b,1);
 }
 return R;
}
const h=(a,b,c,d)=>cycle([q(a),join(b,c),q(d)]);
const opt=[1,3,5], set=new Set();
for(const a of opt)for(const b of opt)for(const c of opt)for(const d of opt)set.add(h(a,b,c,d));
const homogeneous=opt.map(x=>[x,h(x,x,x,x)]);
const v=make(mk(2),[2,2,2,2]), z=make(mk(2),[5,2,2,2]);
const outputs=[dp(v),dp(blue(v)),dp(z),dp(blue(z))];
const P=Array.from({length:16},(_,i)=>i), R=[1,3,0,2], O=P.map(i=>4*R[i>>2]+(i%4)), I=P.map(i=>i<4?R[i]:i), step=(x)=>O[I[x]];
let x=0,vis=[];do{vis.push(x);x=step(x);}while(x!==0&&vis.length<=16);
globalThis.ss={distinct:set.size,homogeneous,outputs,prime:prime(blue(v)),vis,mid:join(5,5)};

const assert=x=>{if(!x)throw Error("check failed")};
assert(globalThis.ss.distinct===36&&globalThis.ss.vis.length===16&&globalThis.ss.prime);
assert(""+globalThis.ss.outputs==="428789169,530378225,428789169,530777403");
assert(JSON.stringify(globalThis.ss.homogeneous)==="[[1,310181025],[3,366162849],[5,428789169]]");

function closure(R,i,j){let s=1<<i|1<<j,piv=R[i],L=1<<j;while(L&&s!==65535){const e=L&-L;L^=e;const k=31-Math.clz32(e),z=(R[k]^piv)&~s;s|=z;L|=z;}return s;}
const t={cross:0,prime:0,H4};
for(let u=0;u<32768;u++){
 const Q=u&7, B=[u>>3&7,u>>6&7,u>>9&7,u>>12&7];
 const R=os(blue(make(mk(Q),B)));let any=false, cross=false;
 for(let i=0;i<16;i++)for(let j=i+1;j<16;j++){const C=closure(R,i,j);if(C!==65535){any=true;if((C & ~(15<<((i>>2)*4)))!==0)cross=true;}}
 if(cross){t.cross++;if(!t.first)t.first={Q,B};}if(!any)t.prime++;
}
globalThis.s16test=t;assert(t.cross===576&&t.prime===4572);

if(typeof console!=="undefined")console.log(JSON.stringify({examples,s16:globalThis.ss,census:t},null,2));
