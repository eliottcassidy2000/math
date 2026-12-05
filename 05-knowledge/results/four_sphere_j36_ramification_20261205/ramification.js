
const p=101,m=x=>(x%p+p)%p;
function trim(a){while(a.length && !a.at(-1))a.pop();return a}
function add(a,b,s=1){return trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>m((a[i]||0)+s*(b[i]||0))))}
function mul(a,b){return a.reduce((v,c,i)=>add(v,Array(i).fill(0).concat(b.map(x=>m(x*c)))),[])}
function inv(a){for(let x=1;x<p;x++)if(m(a*x)===1)return x;throw Error("zero")}
function rem(a,b){while(a.length>=b.length)a=add(a,Array(a.length-b.length).fill(0).concat(b),-m(a.at(-1)*inv(b.at(-1))));return a}
function gcd(a,b){while(b.length)[a,b]=[b,rem(a,b)];return a.map(x=>m(x*inv(a.at(-1))))}
function der(a){return trim(a.slice(1).map((x,i)=>m(x*(i+1))))}
function ev(a,x){return a.reduceRight((v,y)=>m(v*x+y),0)}
const I=[85,12,91,90,95,24,23,10,48,63,72,8,22].reverse(),J=[33,26,59,82,57,1,45,98,16,62,96,56,65,97,57,61,0,42,77].reverse();
const D=add(mul(J,J),mul(mul(I,I),I),-4),W=add(mul(I,der(J)).map(x=>m(2*x)),mul(J,der(I)),-3);

function div(a,b){let q=[];while(a.length>=b.length){let i=a.length-b.length,c=m(a.at(-1)*inv(b.at(-1)));q[i]=c;a=add(a,Array(i).fill(0).concat(b),-c);}if(a.length)throw Error('remainder');return Array.from(q,x=>x||0);}
function pow(a,n){let r=1;for(;n;n>>=1,a=m(a*a))if(n&1)r=m(r*a);return r;}
function res(a,b){if(!b.length)return 0;let A=a.length-1,B=b.length-1;if(!B)return pow(b[0],A);if(A<B)return m(((A*B)%2?-1:1)*res(b,a));let r=rem(a,b);if(!r.length)return 0;return m(((A*B)%2?-1:1)*pow(b.at(-1), A-(r.length-1))*res(b,r));}
function equal(a,b){if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify({a,b}));}
const spine=[0,58,26,1], jnum=mul(mul(I,I),I).map(x=>m(4*x));
equal([I.length-1,J.length-1,D.length-1,W.length-1],[12,18,34,27]);
equal(gcd(D,der(D)),spine);
equal(gcd(D,W),spine);
equal(gcd(D,I),[1]); equal(gcd(D,J),[1]); equal(gcd(I,J),[1]);
equal(gcd(I,der(I)),[1]); equal(gcd(J,der(J)),[1]);
const W0=div(W,spine); equal([W0.length-1],[24]);
let R=[],basis=[1];
for(let i=0;i<=24;i++){
 const v=res(W0,add(jnum,D,-i));
 R=add(R,basis,m((v-ev(R,i))*inv(ev(basis,i))));
 basis=mul(basis,[m(-i),1]);
}
for(let i=25;i<=35;i++)equal([ev(R,i)],[res(W0,add(jnum,D,-i))]);
equal([R.length-1,ev(R,0),ev(R,100)],[24,56,85]);
equal(gcd(R,der(R)),[1]);
console.log(JSON.stringify({W0,R}));
