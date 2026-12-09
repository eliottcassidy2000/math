"use strict";
function pw(a,n,p){let z=1n;for(;n;n/=2n,a=a*a%p)if(n%2n)z=z*a%p;return z;}
function ok(b,s){if(!b)throw Error(s);}
function ord(a,m){for(let j=1n;j<=m;j++)if(pw(a,j,m)===1n)return j;}
for(let j=1n;j<=40n;j++){
 const k=2n**j, p=j%2n?29n:53n;
 const e=pw(2n,k,p-1n)+1n;
 ok(pw(2n,e,p)===3n,"Fermat-index congruence");
}
ok(509n+2n===7n*73n&&509n+4n===27n*19n,"18 rails");
ok(ord(2n,9n)===6n&&ord(2n,11n)===10n&&ord(2n,17n)===8n&&ord(2n,19n)===18n,"clock orders");
const s=n=>{let r=0;for(let d=1;d<n;d++)if(n%d===0)r+=d;return r;}
ok(s(6)===6&&s(18)===21&&s(21)===11,"aliquot");
for(let x=0n;x<19n;x++){
 let a=x,b=x;
 for(let j=0;j<6;j++){a=10n*a%19n;b=10n*(3n*b+1n)%19n;}
 ok(a===11n*x%19n&&b===x,"six steps");
}
console.log("dyadic sieve, 18 rails, aliquot and mod-19 replay passed");