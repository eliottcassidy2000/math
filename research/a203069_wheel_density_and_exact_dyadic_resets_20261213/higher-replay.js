"use strict";
function possible(n,m){
 if(n===0||m===1)return true;
 for(let w=Math.ceil(n/2/m)*m;w<=n;w+=m)if(possible(n-w,m/2))return true;
 return false;
}
function lens(q,L,B){
 let s=((q/2-1)*B-2*(q-1)*L)/2;
 return [s,s+q/8];
}
const checks=[];
for(const [q,L,first,last] of [[64,56,228,230],[128,232,936,942]])for(let b=first;b<=last;b+=2){
 const l=lens(q,L,b);if(l.some(n=>possible(n,q/4)))throw Error(JSON.stringify([q,L,b,l]));
 checks.push([q,b,l]);
}
if(!lens(128,232,944).some(n=>possible(n,32)))throw Error("wrong endpoint");
console.log(checks);
