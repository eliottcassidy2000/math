// Outward interval certificate for the narrow Dirichlet beta prime window.
"use strict";
const Q=10n**30n;
const need=(v,m)=>{if(!v)throw Error(m);};
function floor(a,b){if(b<=0n)throw Error("denominator");return a>=0n?a/b:-((-a+b-1n)/b);}
const ceil=(a,b)=>-floor(-a,b);
function I(a,b=1){return [floor(BigInt(a)*Q,BigInt(b)),ceil(BigInt(a)*Q,BigInt(b))];}
const add=([a,b],[c,d])=>[a+c,b+d],neg=([a,b])=>[-b,-a],sub=(a,b)=>add(a,neg(b));
function mul([a,b],[c,d]){const z=[a*c,a*d,b*c,b*d].sort((x,y)=>x<y?-1:x>y?1:0);return [floor(z[0],Q),ceil(z[3],Q)];}
function div(x,[a,b]){return mul(x,[floor(Q*Q,b),ceil(Q*Q,a)]);}
const pow=(a,n)=>{let z=I(1);while(n--)z=mul(z,a);return z;};
function rt(n){if(n===0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y;}}
function sqrt([a,b]){const l=rt(a*Q),u=rt(b*Q);return [l,u*u===b*Q?u:u+1n];}
function logNear(x){
 const w=div(sub(x,I(1)),add(x,I(1))),w2=pow(w,2);need(w[0]>=0n&&w[1]<I(1,2)[0],"log domain");
 let t=w,z=I(0);
 for(let k=0;k<115;k++){z=add(z,div(t,I(2*k+1)));t=mul(t,w2);}
 z=mul(I(2),z);
 // With w<1/2 the omitted real tail is <2^-228 < 1/Q.
 return [z[0],z[1]+1n];
}
const log2=logNear(I(2));
function log(x){
 let k=0;
 while(x[0]>=2n*Q){x=div(x,I(2));k++;}
 need(x[0]>=Q&&x[1]<3n*Q,"log normalization");
 return add(logNear(x),mul(I(k),log2));
}
function atanInv(q){
 const x=I(1,q), xx=neg(pow(x,2));
 let t=x,z=I(0);
 for(let k=0;k<50;k++){z=add(z,div(t,I(2*k+1)));t=mul(t,xx);}
 return [z[0]-1n,z[1]+1n];
}
const pi=sub(mul(I(16),atanInv(5)),mul(I(4),atanInv(239)));
// First 24 positive ordinate intervals [n/1e6,(n+1)/1e6], from
// https://www.lmfdb.org/L/1/2e2/4.3/r1/0/0 (complete below 58).
const ord=[6020948,10243770,12988098,16342607,18291993,21450611,23278376,25728756,28359634,29656384,32592186,34199957,36142880,38511923,40322674,41807084,44617891,45599584,47741562,49723129,51686093,52768820,55267543,56934374];

const abs=([a,b])=>a>=0n?[a,b]:b<=0n?[-b,-a]:[0n,(-a>b?-a:b)];
function cos(x){
 let d=0;
 while(abs(x)[1]>Q){x=div(x,I(2));d++;}
 const y=neg(pow(x,2));let q=I(1),t=I(1);
 for(let j=1;j<=24;j++){t=div(mul(t,y),I((2*j-1)*2*j));q=add(q,t);}
 q=[q[0]-1n,q[1]+1n];
 for(let j=0;j<d;j++)q=sub(mul(I(2),pow(q,2)),I(1));
 return q;
}
function expI(x){let z=I(1),t=I(1);for(let i=1;i<=60;i++){t=div(mul(t,x),I(i));z=add(z,t);}return [z[0],z[1]+1n];}
const loga=mul(I(2000),log(I(1000001,1000000)));
const ws=[138,176,87].map(i=>mul(I(i),loga)), v=mul(I(166),loga),u=I(207,500);
const L=mul(I(733),loga);
need(ord.length===24&&ord[23]<58000000,"head height");
const poly=Array(5).fill().map(()=>I(0));
for(const g of ord){
 const x=[I(g,1000000)[0],I(g+1,1000000)[1]];
 const B=ws.map((w,j)=>{
  const s=add(div(sub(I(1),cos(mul(x,w))),I(2)),j?I(1,4000000):I(0));
  return div(mul(I(2),sqrt([s[0]>=0n?s[0]:0n,s[1]])),mul(x,w));
 });
 B.push(div(abs(add(cos(mul(x,v)),u)),add(I(1),u)));
 const der=[...ws,mul(I(2),v)];
 let p=[I(1)];
 for(let i=0;i<4;i++){
  const q=Array(p.length+1).fill().map(()=>I(0));
  for(let j=0;j<p.length;j++){q[j]=add(q[j],mul(p[j],B[i]));q[j+1]=add(q[j+1],mul(p[j],der[i]));}
  p=q;
 }
 for(let j=0;j<5;j++)poly[j]=add(poly[j],mul(I(2),p[j]));
}
const pbound=[I(3391,10000),I(253,100),I(336,100),I(206,100),I(55,100)];
for(let j=0;j<5;j++)need(poly[j][1]<pbound[j][0],"head coefficient "+j);
const T=I(58), t2=pow(T,2),t3=pow(T,3);
const zz=sub(log(div(I(116),pi)),I(1));
const remainder=add(mul(div(I(3),mul(pi,t2)),add(div(zz,I(2)),I(1,4))),
                    div(sub(add(mul(I(3),log(T)),I(1)),I(48)),t3));
function pref(base){return ws.reduce((c,w)=>mul(c,div(base,w)),I(1));}
const tail=mul(pref(I(2000002,1000000)),remainder);
const slope=mul(mul(pref(I(2003,1000)),remainder),add(L,I(3,58)));
need(tail[1]<I(1245,10000)[0]&&slope[1]<I(193,1000)[0],"tail estimates");
need(expI(L)[1]<I(434,100)[0],"window width");
need(expI(mul(L,I(3,2)))[1]<I(903,100)[0],"derivative multiplier");
const ll=I(105), e=I(2718,1000);
need(expI(I(1))[0]>e[1],"e bound");
need(div(I(214),pow(e,8))[1]<Q,"higher power base count");
const ht=div(I(324),pow(e,17)), ut=div(I(140*105),pow(e,52));
const extra=add(add(div(I(346,100),ll),div(I(672,100),pow(ll,2))),
            add(add(div(I(1236,100),pow(ll,3)),div(I(132,10),pow(ll,4))),
                add(div(I(260),pow(ll,3)),add(ht,ut))));
const ok=sub(mul(I(36,1000),sub(I(1),div(I(1),pow(e,105)))),extra);
need(ok[0]>I(1,500)[1],"cutoff margin");
console.log(JSON.stringify(Object.fromEntries(Object.entries({head:poly.map(x=>x[1]),tail:tail[1],slope:slope[1],ratio:expI(L)[1],margin:ok[0]}).map(([k,v])=>[k,Array.isArray(v)?v.map(x=>Number(x)/Number(Q)):Number(v)/Number(Q)]))));
