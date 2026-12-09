'use strict';
const eq=(a,b)=>{if(String(a)!==String(b))throw Error(String(a)+' != '+String(b));};
const assert=(a,m)=>{if(!a)throw Error(m);};
const A=x=>x<0n?-x:x, v=x=>{assert(x!==0n,'zero valuation');let k=0;x=A(x);while(x%2n===0n){x/=2n;k++;}return k;};
const f=n=>(1n<<BigInt(2**n))+1n, mod=(x,p)=>(x%p+p)%p;
const prod=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const norm=([a,b])=>a*a+b*b, mul=(a,b)=>a*b;
function sqrt(x){if(x<2n)return x;let r=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){const t=(r+x/r)/2n;if(t>=r)return r;r=t;}}
function factorPair(X,p){
 let r=p,s=X%p;
 while(s*s>p)[r,s]=[s,r%s];
 let a=s,b=sqrt(p-s*s);eq(a*a+b*b,p);
 if(a%2n===0n)[a,b]=[b,a];
 if(mod(a+b*X,p)!==0n)b=-b;
 eq(mod(a+b*X,p),0n);
 let w=prod([1n,X],[a,-b]);
 assert(w.every(t=>t%p===0n),'Gaussian divisibility');w=w.map(t=>t/p);
 return [[a,b],w];
}
const banks=[
 [641n,6700417n],
 [274177n,67280421310721n],
 [59649589127497217n,5704689200685129054721n],
 [1238926361552897n,93461639715357977769163558199606896584051237541638188580280321n]
];
for(let j=0;j<4;j++){
 const n=j+5,N=f(n),[p,q]=banks[j],X=1n<<BigInt(2**(n-1));
 eq(p*q,N);const [U,W]=factorPair(X,p);
 eq(norm(U),p);eq(norm(W),q);eq(prod(U,W),[1n,X]);
 const alt=prod([U[0],-U[1]],W);
 eq(norm(alt),N);
 eq([v(p-1n),v(q-1n),v(U[1]),v(W[1]),v(alt[1])],[[7,7,2,2,3],[8,8,2,2,3],[9,9,2,2,3],[11,11,3,3,4]][j]);
 if(j===0){eq(U,[25n,4n]);eq(W,[409n,2556n]);eq(alt,[20449n,62264n]);eq(A(U[0])+A(U[1]),29n);}
}
let short=[];
for(let n=1;n<8;n++)for(let a=1n;a<=28n;a++)for(let b=1n;a+b<=29n;b++){
 let d=a*a+b*b;
 if(d>1n&&d<f(n)&&f(n)%d===0n)short.push([n,a,b,d].join());
}
eq(short.sort(),['5,25,4,641','5,4,25,641']);
console.log('First proper marked torus: F5, norm 641, systole 29. F8 needs the next dyadic split.');
