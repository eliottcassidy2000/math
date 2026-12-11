const certify = function(beg,pad){
const Q=10n**9n, C=n=>[BigInt(n),BigInt(n)],ONE=C(Q),HALF=C(Q/2n);
const lo=(x,y)=>x<y?x:y,hi=(x,y)=>x>y?x:y, floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b);
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[1],a[1]-b[0]],mul=(a,b)=>{const p=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return [floor(p.reduce(lo),Q),ceil(p.reduce(hi),Q)]};
const half=a=>[floor(a[0],2n),ceil(a[1],2n)];
const divPos=(a,b)=>[floor(a[0]*Q,b[1]),ceil(a[1]*Q,b[0])];
const sq=n=>{
 if(n===0n)return 0n;
 if(n<0n)throw Error("negative radicand");
 let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));
 while(true){let y=(x+n/x)/2n;if(y>=x)return x*x===n?x:x+1n;x=y;}
};
let todo=[[[beg,390100000n],[0n,2n*Q-5n*beg],[150000000n,221000000n],[150000000n,221000000n]]],nodes=0, good=0, prune=0, max=-Q, unresolved=0;
while(todo.length){
 const box=todo.pop(),[r,D0,x,y]=box; let D=D0.slice();nodes++;
 const U=sub(HALF,r),tau=sub(C(2n*Q),mul(C(5n*Q),r)),m=sub(mul(C(4n*Q),r),C(3n*Q/2n));
 if(D[0]>tau[1]){prune++;continue;}
 const W=sub(mul(C(4n*Q),r),ONE);
 let w=sub(sub(W,x),y);
 if(w[1]<150000000n||w[0]>221000000n||y[0]>w[1]){prune++;continue;}
 w=[hi(w[0],150000000n),lo(w[1],221000000n)];
 const l=[x,y,w].map(u=>sub(U,half(u)));
 if(l.some(u=>u[1]<0n)){prune++;continue;}
 for(const u of l)u[0]=hi(0n,u[0]);
 const db=[x,y,w].map((u,i)=>mul(u,l[i]));
 const hh=[[0,1,2],[0,2,1],[1,2,0]].map(([i,j,k])=>half(sub(add(db[i],db[j]),db[k])));
 if(hh.some(u=>u[1]<0n)){prune++;continue;}
 for(const u of hh)u[0]=hi(0n,u[0]);
 const L2=hh.map((u,k)=>divPos(mul(u,u),mul([x,x,y][k],[y,w,w][k])));
 const tr=l.reduce((s,u)=>add(s,mul(u,u)),C(0n));
 const tr2=add(tr,mul(C(2n*Q),L2.reduce(add,C(0n))));
 let disc2=sub(mul(C(2n*Q),tr2),mul(tau,tau));
 if(disc2[1]<0n){prune++;continue;}
 let disc=[hi(0n,sq(hi(0n,disc2[0])*Q)-1n),lo(tau[1],sq(hi(0n,disc2[1])*Q))];
 if(disc[0]>disc[1]){prune++;continue;}
 const high=half(add(tau,disc)),low=half(sub(tau,disc));
 low[0]=hi(0n,low[0]);
 if(D[0]>high[1]){prune++;continue;} D[1]=lo(D[1],high[1]);
 const Aall=sub(HALF,divPos(U,W));
 const V=sub(half(l[0]),divPos(add(L2[0],L2[1]),x));
 V[0]=hi(0n,V[0]);V[1]=lo(V[1],mul(Aall,high)[1]);
 if(V[0]>V[1]){prune++;continue;}

 let amin=0n;
 if(D[0]>low[1]&&disc[1]>0n){
   const x0=floor((D[0]-low[1])*Q,disc[1]);
   if(x0>Q){prune++;continue;}
   const top=sub(V,mul(low,Aall))[0];
   if(top>0n){
     const AA=floor(top*Q,disc[1]);
     if(AA>Aall[1]){prune++;continue;}
     const v0=hi(0n,sq(AA*x0)-1n-sq((r[1]-AA)*(Q-x0)));
     amin=floor(v0*v0,Q);
   }
 }
 const ss=hi(Q/2n,Q-r[1]-D[1]+amin);
 if(ss>2n*r[1]+pad){prune++;continue;}
 const s=C(ss);
 const lambda=divPos(mul(U,m),add(half(m),[0n,V[1]]));
 let z=half(s),u=sub(sub(ONE,r),z);u[0]=hi(u[0],Q/5n);
 if(u[0]>u[1]){prune++;continue;}
 const B=add(u,divPos(mul(mul(C(4n*Q),m),z),u));
 const P=sub(add(mul(u,u),D),mul(mul(C(2n*Q),U),sub(ONE,s)));
 const g=sub(P,mul(lambda,mul(B,B)))[1];
 if(g< -pad){good++;max=hi(max,g);continue;}
 const dim=box.map(x=>x[1]-x[0]).reduce((j,w,i,v)=>w>v[j]?i:j,0),t=box[dim];
 if(t[1]-t[0]<40n){unresolved++;if(unresolved>=5)return {nodes,good,prune,max:String(max),unresolved,g:String(g),box:box.map(v=>v.map(String))};continue;}
 const mid=(t[0]+t[1])/2n;
 const b1=box.slice(),b2=box.slice();b1[dim]=[t[0],mid];b2[dim]=[mid,t[1]];todo.push(b1,b2);
}
return {nodes,good,prune,max:String(max),unresolved};
};



const cert = (beg=389950000n,end=390100000n,pad=0n) => {
const Q=10n**9n,C=x=>[BigInt(x),BigInt(x)],lo=(a,b)=>a<b?a:b,hi=(a,b)=>a>b?a:b;
const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b);
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[1],a[1]-b[0]];
const mul=(a,b)=>{let v=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return [floor(v.reduce(lo),Q),ceil(v.reduce(hi),Q)];};
const dv=(a,b)=>{let r=[floor(a[0]*Q,b[0]),floor(a[0]*Q,b[1]),floor(a[1]*Q,b[0]),floor(a[1]*Q,b[1])],s=[ceil(a[0]*Q,b[0]),ceil(a[0]*Q,b[1]),ceil(a[1]*Q,b[0]),ceil(a[1]*Q,b[1])];return [r.reduce(lo),s.reduce(hi)];};
const rt=n=>{if(n<=0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x*x===n?x:x+1n;x=y;}};
let todo=[[[beg,end],[0n,2n*Q-5n*beg],[0n,2n*Q-5n*beg],[0n,250000000n]]], nodes=0,good=0,prune=0,max=-Q,tot=Date.now();
const HALF=C(Q/2n),ONE=C(Q);
while(todo.length){
 const box=todo.pop(),[r,v0,D,a]=box;nodes++;
 const U=sub(HALF,r),T=sub(C(2n*Q),mul(C(5n*Q),r)),m=sub(U,T);
 if(v0[0]>T[1]){prune++;continue;}
 const v=[v0[0],lo(v0[1],T[1])],w=sub(T,v);
 if(D[0]>hi(v[1],w[1])){prune++;continue;}
 let s=add(sub(sub(ONE,r),D),a);
 if(s[0]>2n*r[1]+pad||s[1]<Q/2n){prune++;continue;}
 s=[hi(s[0],Q/2n),lo(s[1],2n*r[1]+pad)];
 const lambda=sub(mul(C(2n*Q),U),v);
 const Ap=sub(HALF,dv(U,mul(C(2n*Q),lambda)));
 // Need e_A squared >= (D - w)/(v - w) when D>w.
 if(D[0]>w[1]){
   const den=v[1]-w[0];
   if(den<=0n){prune++;continue;}
   const t=floor((D[0]-w[1])*Q,den);
   if(t>Q){prune++;continue;}
   const lt=rt(hi(0n,Ap[0])*t)-1n;
   const right=rt(a[1]*Q)+rt(hi(0n,r[1]-Ap[0])*(Q-t));
   if(lt>right){prune++;continue;}
 }
 const vv=mul(v,Ap)[1],tr=mul(T,r)[1];
 const zz=sub(T,D);zz[0]=hi(0n,zz[0]);zz[1]=hi(0n,zz[1]);
 const sc=mul(r,D)[0]-mul(T,a)[1];
 const da=mul(D,a)[1],tb=mul(zz,sub(r,a))[1];
 const V=lo(vv,sc>0n?da+tb+2n*rt(da*tb):tr);
 const L=dv(mul(U,m),add(mul(HALF,m),[0n,V]));
 let z=mul(HALF,s),u=sub(sub(ONE,r),z);u[0]=hi(u[0],Q/5n);
 if(u[0]>u[1]){prune++;continue;}
 const B=add(u,dv(mul(mul(C(4n*Q),m),z),u));
 const P=sub(add(mul(u,u),D),mul(mul(C(2n*Q),U),sub(ONE,s)));
 const g=sub(P,mul(L,mul(B,B)))[1];
 if(g< -pad){good++;max=hi(max,g);continue;}
 const k=box.map(x=>x[1]-x[0]).reduce((j,w,i,v)=>w>v[j]?i:j,0),x=box[k];
 if(x[1]-x[0]<40n)return {nodes,good,prune,max:String(max),fail:box.map(x=>x.map(String)),g:String(g)};
 const mid=(x[0]+x[1])/2n,Lb=box.slice(),Rb=box.slice();
 Lb[k]=[x[0],mid];Rb[k]=[mid,x[1]];todo.push(Lb,Rb);
 if(nodes>6000000)return {nodes,good,prune,max:String(max),lim:1,elapsed:Date.now()-tot};
}
return {nodes,good,prune,max:String(max),elapsed:Date.now()-tot};
};
const t=certify(390000000n,10n),d=cert(390000000n,390100000n,10n),lower=certify(389950000n,0n);
if(t.nodes!==670743||t.good!==271122||t.prune!==64250||t.unresolved!==0||t.max!=="-14")throw Error(JSON.stringify(t));
if(d.nodes!==71691||d.good!==12986||d.prune!==22860||d.fail||d.lim||d.max!=="-22")throw Error(JSON.stringify(d));
if(lower.nodes!==2385043||lower.good!==979109||lower.prune!==213413||lower.unresolved!==0||lower.max!=="-1")throw Error(JSON.stringify(lower));
console.log({t,d,lower});
