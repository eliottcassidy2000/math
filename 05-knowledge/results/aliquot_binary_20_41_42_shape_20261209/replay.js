"use strict";
const ok=(v,s)=>{if(!v)throw Error(s);};
function prime(n){if(n<2n)return false;if(n%2n===0n)return n===2n;for(let d=3n;d*d<=n;d+=2n)if(n%d===0n)return false;return true;}
function pow(a,n,p){let z=1n;while(n){if(n%2n)z=z*a%p;n/=2n;a=a*a%p;}return z;}
const rows=[];
for(let a=2n;a<=18n;a++){
 const A=2n**a,q=2n*A-3n,n=A*q,p=2n*n+1n;
 ok((2n*A-1n)*(q+1n)===p+1n&&q*q+3n*q+1n===p,"divisor sum and norm");
 if(!prime(q)||!prime(p))continue;
 const u=pow(2n,n/2n,p),v=pow(2n,A,p);
 ok(pow(2n,n,p)===1n,"group order");
 if(u!==1n&&v!==1n)rows.push([a,q,n,p,u,v].map(String));
}
ok(rows.map(r=>r[0]).join()==="2,4,8","first eighteen exponents");
ok(prime(1301n)&&pow(2n,650n,1301n)===1300n,"false leg at 650");
console.log(rows);
