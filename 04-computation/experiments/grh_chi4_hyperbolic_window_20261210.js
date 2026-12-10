// Exact interval certificate for a positive hyperbolic-profile conductor-four GRH window.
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

const ticks=100000000000;const ord=[602094890469,1024377030416,1298809801231,1634260710458,1829199319612,2145061134398,2327837652045,2572875642508,2835963434302,2965638401459,3259218652711,3419995750921,3614288045830,3851192314171,4032267406669,4180708462000,4461789105866,4559958439679,4774156228093,4972312932378,5168609345287,5276882076780,5526754358469,5693437405520];
function sinFromShift(x){return cos(sub(div(pi,I(2)),x));}
const base=log(I(1000001,1000000)),w=mul(I(434000),base),v=mul(I(261000),base),c=add(w,v);
need(w[0]>I(433,1000)[1]&&c[1]<I(7,10)[0]&&expI(mul(I(2),c))[1]<I(803,200)[0],"window and derivative domain");
const delta=div(w,I(10000));
need(delta[1]<I(1,20000)[0],"small hyperbolic scale");
const err0=mul(I(40),pow(delta,2));
let head=I(0),headSlope=I(0);
for(const n of ord){
 const g=[I(n,ticks)[0],I(n+1,ticks)[1]], x=mul(w,g), y=mul(v,g);
 const S=sinFromShift(x),C=cos(x),R=cos(y),P=sinFromShift(y), x2=pow(x,2);
 const bN=sub(mul(sub(I(3),x2),S),mul(mul(I(3),x),C));
 const bD=sub(mul(x,S),mul(x2,C));
 const B=div(mul(I(15),bN),pow(x,5));
 const Bp=mul(I(15),sub(div(bD,pow(x,5)),div(mul(I(5),bN),pow(x,6))));
 const value=add(abs(mul(B,R)),err0);
 const slope=add(abs(sub(mul(mul(w,Bp),R),mul(mul(v,B),P))),mul(c,err0));
 head=add(head,mul(I(2),value));headSlope=add(headSlope,mul(I(2),slope));
}
const T=I(58),wT=mul(w,T),t2=pow(T,2),t3=pow(T,3);
const Z=sub(log(div(I(116),pi)),I(1));
const s3=add(mul(div(I(3),mul(pi,t2)),add(div(Z,I(2)),I(1,4))),
             div(sub(add(mul(I(3),log(T)),I(1)),I(48)),t3));
const envelope=add(mul(I(15),sqrt(add(add(I(1),div(I(3),pow(wT,2))),div(I(9),pow(wT,4))))),mul(I(8000),pow(delta,2)));
const tail=mul(div(envelope,pow(w,3)),s3);
need(head[1]<I(4422,10000)[0]&&tail[1]<I(485,10000)[0],"unshifted spectral budget");
need(add(headSlope,mul(I(2400),s3))[1]<I(122,100)[0],"head and tail shift slope");
const en=expI(c);
const dn=(n)=>mul(I(n),en);
const v1=div(I(62),pow(w,3)),v2=div(I(16),pow(w,2)),v3=div(I(8),w);
const partial=add(add(mul(mul(c,en),v1),mul(mul(I(3),mul(add(I(1),c),en)),v2)),
                  add(mul(mul(I(3),mul(add(I(2),c),en)),v3),mul(add(I(3),c),en)));
need(partial[1]<I(2400)[0]&&mul(I(24),mul(pow(c,2),en))[1]<I(24)[0],"uniform shifted derivatives");
const em=expI(mul(I(3,2),mul(I(2),c)));
need(div(em,w)[1]<I(20)[0]&&mul(em,add(div(I(4),pow(w,2)),div(I(3,2),w)))[1]<I(220)[0],"kernel and derivative norms");
const ell=I(190), base2=I(2);
const negMass=mul(mul(I(9,1000),sub(I(1),div(c,ell))),sub(I(1),div(I(1),pow(base2,190))));
const errors=add(add(div(I(122,100),ell),div(I(48),pow(ell,2))),
 add(div(I(260),pow(ell,3)),add(div(I(324),pow(base2,31)),div(I(26600),pow(base2,95)))));
const margin=sub(negMass,errors);
need(margin[0]>I(1,1000)[1],"cutoff at log X=190");
console.log(Object.fromEntries(Object.entries({width:expI(mul(I(2),c))[1],head:head[1],tail:tail[1],slope:add(headSlope,mul(I(2400),s3))[1],derivativeVariation:partial[1],cutoffMargin:margin[0]}).map(([k,v])=>[k,Number(v)/Number(Q)])));