// Table-free BigInt interval certificate for the Dirichlet beta prime window.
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
let H=I(0);for(let n=1;n<=128;n++)H=add(H,I(1,n));
const gam0=add(sub(sub(H,mul(I(7),log2)),I(1,256)),I(1,12*128*128));
const gamma=[sub(gam0,I(1,120n*128n**4n))[0],gam0[1]];
function beta(s){
 const K=50;let b=[],d=[];
 for(let j=0;j<K;j++){
  const n=BigInt(2*j+1);
  b.push(I(1,n**BigInt(s)));
  d.push(neg(mul(b[j],log(I(n)))));
 }
 let B=I(0),D=I(0);
 for(let k=0;k<K;k++){
  const c=I(1,2n**BigInt(k+1));
  B=add(B,mul(c,b[0]));D=add(D,mul(c,d[0]));
  b=b.slice(0,-1).map((v,i)=>sub(v,b[i+1]));
  d=d.slice(0,-1).map((v,i)=>sub(v,d[i+1]));
 }
 const t=I(1,2n**BigInt(K))[1];
 return [[B[0],B[1]+t],[D[0]-2n*t,D[1]+2n*t]];
}
function E(s){
 const psi=s===1?neg(gamma):sub(sub(I(2),mul(I(2),log2)),gamma);
 const [b,d]=beta(s);
 const L=sub(mul(I(1,2),add(log(div(I(4),pi)),psi)),neg(div(d,b)));
 return div(L,I(2*s-1,2));
}
const e1=E(1),e2=E(2),T=I(11,2),t=pow(T,2);
need(log(div(I(15),pi))[1]<I(1567,1000)[0],"zero-free height");
const D=div(sub(e1,e2),I(2));
const A=add(I(1),div(I(1,4),t)),B=add(I(1),div(I(9,4),t));
const S2=mul(A,e1),S4=mul(mul(A,B),D), S3=sqrt(mul(S2,S4));
need(S3[1]<I(173,10000)[0],"inverse cube");
const w=mul(I(656000),log(I(1000001,1000000)));
need(w[0]>I(6559,10000)[1]&&w[1]<I(656,1000)[0],"log box width");
// |F_j(0-i gamma)| <= 2.000002/(w gamma).
need(mul(pow(div(I(2000002,1000000),w),3),S3)[1]<I(4892,10000)[0],"zero budget");
// On shifted lines use 2.003 and three times the product derivative estimate.
const der=mul(mul(I(252,100),pow(div(I(2003,1000),w),3)),S3);
need(add(der,mul(I(3,2),w))[1]<I(223,100)[0],"shift slope");
function expI(x){let z=I(1),t=I(1);for(let i=1;i<=60;i++){t=div(mul(t,x),I(i));z=add(z,t);}return [z[0],z[1]+1n];}
need(expI(mul(I(3),w))[1]<I(716,100)[0],"window width");
need(expI(mul(I(9,2),w))[1]<I(20)[0],"log-kernel exponent");
const L=I(230);
const rem=add(add(div(I(223,100),L),div(I(200),pow(L,3))),
          add(I(125n*232n**2n,2n**38n),I(250n*230n,2n**115n)));
const margin=sub(mul(I(108,10000),sub(I(1),I(1,2n**230n))),rem);
need(margin[0]>I(1,1000)[1],"cutoff margin");
console.log(JSON.stringify(Object.fromEntries(Object.entries({e1,e2,S2,S4,S3,ratio:expI(mul(I(3),w)),der}).map(([k,v])=>[k,v.map(x=>Number(x)/Number(Q))]))));
