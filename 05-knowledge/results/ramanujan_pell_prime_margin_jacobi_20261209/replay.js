"use strict";
const assert=(v,m)=>{if(!v)throw Error(m)};
const lo=(p,q)=>4n*p*p<5n*q*q;
const good=(p,q)=>lo(p,q)&&4n*p*p*50000n**2n>5n*q*q*49999n**2n;
assert(lo(19n,17n)&&!lo(161n,144n)&&!good(19n,17n)&&good(180n,161n),'Farey bracket and target');
assert(161n*17n-144n*19n===1n,'Farey neighbors');
for(let q=1n;q<161n;q++)for(let p=q;p<2n*q;p++)assert(!good(p,q),'shorter rational');
let p=1n,q=1n;const pell=[];for(let j=0;j<5;j++){assert(5n*q*q-4n*p*p===1n,'Pell');pell.push([String(p),String(q)]);[p,q]=[9n*p+10n*q,8n*p+9n*q]}
function C(n,k){let r=1n;for(let i=1n;i<=k;i++)r=r*(n-i+1n)/i;return r}
let s=0n;for(let m=0n;m<=128n;m++){s+=(2n*m+19n)*C(m+18n,18n)**2n;assert(s===19n*C(m+19n,19n)**2n,'anchor norm telescope')}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const coeff=[64*161,80*180-100*161,-125*180];const g=coeff.map(Math.abs).reduce(gcd);
assert(coeff.map(x=>x/g).join()==='2576,-425,-5625','one prime family weights');
console.log(JSON.stringify({pell,shortest:[180,161],roundingPenalty:.1*(1-180/(161*Math.sqrt(5)/2)),weights:coeff.map(x=>x/g),gramChecks:129}));