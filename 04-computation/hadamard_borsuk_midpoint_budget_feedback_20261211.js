const certify = function(beg=390000000n, initial=null){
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
let todo=initial??[[[beg,390055000n],[0n,2n*Q-5n*beg],[0n,250000000n]]],nodes=0, good=0, prune=0, max=-Q, unresolved=0;
while(todo.length){
 const box=todo.pop(),[r,D,a]=box;nodes++;
 const U=sub(HALF,r),tau=sub(C(2n*Q),mul(C(5n*Q),r)),m=sub(mul(C(4n*Q),r),C(3n*Q/2n));
 let s=add(sub(sub(ONE,r),D),a);
 if(s[0]>2n*r[1]||D[0]>tau[1]){prune++;continue;}
 s=[hi(s[0],Q/2n),lo(s[1],2n*r[1])];
 const rr=sub(tau,D);rr[0]=hi(0n,rr[0]);rr[1]=hi(0n,rr[1]);
 let z=half(s),u=sub(sub(ONE,r),z);u[0]=hi(u[0],Q/5n);
 if(u[0]>u[1]){prune++;continue;}
 const B=add(u,divPos(mul(mul(C(4n*Q),m),z),u)), B2=mul(B,B);
 const P=sub(add(mul(u,u),D),mul(mul(C(2n*Q),U),sub(ONE,s)));
 if(P[1]<=0n){prune++;continue;}
 const Usm=mul(U,m);
 const Vmin=hi(0n,divPos(C(mul(Usm,B2)[0]),C(P[1]))[0]-half(m)[1]);

 let VP=hi(0n,mul(tau,r)[1]), leaf=false;
 const gam=[0n,1n,2n,4n,8n,16n,32n,64n];
 const charges=gam.map(j=>{
   const v=C((1n+j)*Vmin), t=add(r,mul(C((1n+j)*Q),tau));
   const disc=sub(mul(t,t),mul(C(4n*Q),v));
   const den=add(t,C(sq(hi(0n,disc[1])*Q)));
   const eig=divPos(C(2n*(1n+j)*Vmin),den)[0];
   return mul(C(2n*eig),sub(s,HALF))[0];
 });
 let g=-Q;
 for(let it=0;it<8;it++){
   if(VP<Vmin){prune++;leaf=true;break;}
   g=sub(P,mul(divPos(Usm,add(half(m),C(VP))),B2))[1];
   if(g<0n){good++;max=hi(max,g);leaf=true;break;}
   const au=gam.reduce((u,j,h)=>lo(u,a[1]+j*g-charges[h]),a[1]);
   if(au<0n){prune++;leaf=true;break;}
   const ap=[0n,au], Da=mul(D,ap)[1];
   const Tbt=mul(rr,sub(r,C(au)))[1];
   const diff=mul(D,r)[0]-mul(tau,ap)[1];
   if(diff<=0n)break;
   const vb=Da+Tbt+2n*sq(Da*Tbt);
   if(vb>=VP)break;
   VP=vb;
 }
 if(leaf)continue;
 const dim=box.map(x=>x[1]-x[0]).reduce((j,w,i,v)=>w>v[j]?i:j,0),t=box[dim];
 if(t[1]-t[0]<100n){unresolved++;if(unresolved>=5)return {nodes,good,prune,max:String(max),unresolved,g:String(g),box:box.map(v=>v.map(String))};continue;}
 const mid=(t[0]+t[1])/2n;
 const b1=box.slice(),b2=box.slice();b1[dim]=[t[0],mid];b2[dim]=[mid,t[1]];todo.push(b1,b2);
}
return {nodes,good,prune,max:String(max),unresolved};
};


const small=certify(390000000n,[[[389999000n,390001000n],[47325000n,47335000n],[19745000n,19755000n]]]);
if(small.unresolved||small.nodes!==1||small.prune!==1)throw Error(JSON.stringify(small));
console.log({small});
if(typeof process!=="undefined"&&process.argv.includes("--wide")){
 const out=certify();
 if(out.nodes!==1644655||out.good!==73||out.prune!==822255||
    out.max!=="-1"||out.unresolved!==0)throw Error(JSON.stringify(out));
 console.log(out);
}
