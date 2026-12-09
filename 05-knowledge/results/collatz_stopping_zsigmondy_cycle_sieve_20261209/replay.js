"use strict";
const assert=(x,s)=>{if(!x) throw Error(s)};
const mod=(a,q)=>(a%q+q)%q;
function pow(a,b,q){let r=1n;while(b>0n){if(b&1n)r=r*a%q;b>>=1n;a=a*a%q}return r}
function compose(a,b,p,s){const P=p**s,Q=P*p,d=6n*p**(s-1n),I=(Q+1n)/2n;let U=1n,V=0n;
for(let i=0;i<a.length;i++){const R=pow(I,d*b[i],Q),S=pow(3n*I,d*a[i],Q)*R%Q;U=U*S%Q;V=mod(S*V+1n-R,Q)}
return [U,V,P,Q];}
let count=0;
for(let s=1n;s<=8n;s++)for(let a=1n;a<=20n;a++)for(let b=1n;b<=20n;b++)for(let c=1n;c<=4n;c++){
const [U,V,P,Q]=compose([a,c,b],[b,a,c],7n,s),M=a+b+c;
assert(mod(U-1n-P*(4n*M-2n*M),Q)===0n,'slope');
assert(mod(V-P*2n*M,Q)===0n,'drift');count++;
}
for(let s=1n;s<=8n;s++)for(let a=1n;a<=70n;a++)for(let b=1n;b<=70n;b++){
const [U,V,P,Q]=compose([a],[b],7n,s);
assert(mod(U-1n-P*(4n*a-2n*b),Q)===0n,'general slope');
assert(mod(V-P*2n*b,Q)===0n,'general drift');
if((b-2n*a)%7n===0n&&a%7n)assert(U===1n&&V!==0n,'no fixed point');
count++;
}
let a=0n,b=2n;const vals=[String(b)];for(let i=1;i<=6;i++){b=b*b-1n;vals.push(String(b))}
console.log(JSON.stringify({exactAffineRows:count,firstOrbit:vals.slice(0,6)}));