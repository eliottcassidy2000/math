"use strict";
const ok=(x,s)=>{if(!x)throw Error(s);};
function pw(a,e,p){let z=1n;for(;e;e/=2n,a=a*a%p)if(e%2n)z=z*a%p;return z;}
function fs(n){let a=[];for(let d=2n;d*d<=n;d++)while(n%d===0n){n/=d;a.push(d);}if(n>1n)a.push(n);return a;}
function primeCert(p){
 const f=fs(p-1n);ok(f.reduce((a,b)=>a*b,1n)===p-1n,"p minus one");
 for(let a=2n;a<100n;a++)if(pw(a,p-1n,p)===1n&&f.every(l=>pw(a,(p-1n)/l,p)!==1n))return a;
 throw Error("no generator");
}
function squareRoot(x){if(x<2n)return x;let r=1n<<BigInt(Math.ceil(x.toString(2).length/2));while(true){const y=(r+x/r)/2n;if(y>=r)return r;r=y;}}
function seam(n,p){
 const U=1n<<(1n<<(n-1n));let x=p,y=U%p;
 while(y*y>p)[x,y]=[y,x%y];
 let a=y,b=squareRoot(p-a*a);ok(a*a+b*b===p,"Cornacchia");
 if((b*U+a)%p)[a,b]=[b,a];
 const c=(a*U-b)/p,e=(b*U+a)/p;
 ok(a*e-b*c===1n&&a*c+b*e===U,"seam validation");
 return [a,b,c,e];
}
const p5=641n,q5=6700417n,p6=274177n,q6=67280421310721n;
const primes=[p5,q5,p6,q6].map(p=>[p,primeCert(p)].map(String));
ok(p5*q5===(1n<<32n)+1n&&p6*q6===(1n<<64n)+1n,"complete decompositions");
const v5=seam(5n,p5),v6=seam(6n,p6);
ok(v5[1]*6n<v5[0]&&v5[3]*6n<v5[2]&&v6[1]*6n>v6[0]&&v6[3]*6n>v6[2],"opposite Farey chambers");
const anchored=[];
for(let t=4n;t<=25n;t++)for(let m=0n;m<=20n;m++){
 const L=4n*t+2n*m;
 if((L&(L-1n))!==0n)continue;
 const D=1n<<t,B=1n<<m;
 for(let r=1n;r*r*r<D;r+=2n)
   if(r**4n+B*B===1n+D*r)anchored.push([L,t,m,r].map(String));
}
ok(JSON.stringify(anchored)==='[["32","7","2","5"]]','anchor replay');
console.log({primes,v5:v5.map(String),v6:v6.map(String),anchored});
