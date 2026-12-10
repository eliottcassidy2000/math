// node shared_root_radix_lattice_20261210.js
'use strict';
const abs=x=>x<0n?-x:x;
const gcd=(x,y)=>{x=abs(x);y=abs(y);while(y)[x,y]=[y,x%y];return x};
const A=[43n,32n],B=[41n,34n], h=9n,Q=84n;
const pow=(a,j)=>a**BigInt(j);
function H(word){
    // First row of the S264 triangular product; rooted deletion is h^n.
    let a=1n,b=0n,d=0n,x=0n;
    for(const c of word){
        const [u,v]=c==='A'?A:B;
        x=20n*a+v*b-4n*d+h*x;
        b=u*a+Q*b;d=-5n*a;a*=h;
    }
    return x+a;
}
function closed(word){
    const n=word.length;
    let ans=pow(h,n)+20n*BigInt(n)*pow(h,n-1)+20n*BigInt(n-1)*pow(h,n-2);
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
        ans+=(word[i]==='A'?A:B)[0]*(word[j]==='A'?A:B)[1]
            *pow(h,n-j+i-1)*pow(Q,j-i-1);
    return ans;
}
let cases=0, lanes=0, genuineCollisions=[];
for(let n=3;n<=14;n++){
    const lane=Array.from({length:n+1},()=>({base:null,gcd:0n,seen:new Map()}));
    const mod=pow(3n,n-2);
    for(let mask=0;mask<2**n;mask++){
        const w=mask.toString(2).padStart(n,'0').replace(/0/g,'B').replace(/1/g,'A');
        const z=H(w);
        if(z!==closed(w)||z%mod||z%(3n*mod)===0n)throw Error('closed form or valuation');
        const extreme=(w[0]==='A'?A:B)[0]*(w[n-1]==='A'?A:B)[1];
        if(z/mod%3n!==extreme%3n)throw Error('end digit');
        const a=mask.toString(2).replace(/0/g,'').length;
        const f=lane[a];
        if(f.base===null)f.base=z;else f.gcd=gcd(f.gcd,f.base-z);
        const old=f.seen.get(z);if(old&&genuineCollisions.length<5)genuineCollisions.push([old,w]);
        f.seen.set(z,w);
        cases++;
    }
    for(let a=2;a<=n-2;a++){
        if(lane[a].gcd!==50n*mod)throw Error('gcd');
        lanes++;
    }
}
let ordered=0;
for(let k=1;k<=13;k++){
    let prior=null;
    for(let mask=0;mask<2**k;mask++){
        const w=mask.toString(2).padStart(k,'0').replace(/0/g,'B').replace(/1/g,'A')+'B'.repeat(k);
        const z=H(w);if(prior!==null&&z<=prior)throw Error('radix order');
        prior=z;ordered++;
    }
}
console.log(JSON.stringify({cases,lanes,ordered,genuineCollisions}));
