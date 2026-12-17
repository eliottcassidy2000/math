"use strict";
const safe=x=>{if(!Number.isSafeInteger(x))throw Error("overflow");return x;};
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a;}
function rat(a,b){if(!b)throw Error("zero denominator");if(b<0){a=-a;b=-b;}const g=gcd(a,b);return [a/g,b/g];}
const cmp=(a,b)=>a===null?b===null?0:1:b===null?-1:Math.sign(safe(safe(a[0]*b[1])-safe(b[0]*a[1])));
const lfun=(a,b)=>[[[0,1],a,b]];
function diff(P,Q){let res=[],p=0,q=0,x=[0,1];function add(x,a,b){if(!res.length||res.at(-1)[1]!==a||res.at(-1)[2]!==b)res.push([x,a,b]);}
while(true){let p1=P[p+1]?.[0]??null,q1=Q[q+1]?.[0]??null,y=cmp(p1,q1)<=0?p1:q1;let a=safe(P[p][1]-Q[q][1]),b=safe(P[p][2]-Q[q][2]);let s=Math.sign(safe(safe(a*x[0])+safe(b*x[1])))||Math.sign(a)||1;
add(x,s*a,s*b);if(a){let z=rat(-b,a);if(cmp(z,x)>0&&cmp(z,y)<0)add(z,-s*a,-s*b)}
if(y===null)break;if(cmp(p1,y)===0)p++;if(cmp(q1,y)===0)q++;x=y;}return res;}
function rows(n,j,d){let X=Array.from({length:n},(_,i)=>lfun(+(i===j),+(i===j+1)));for(let h=0;h<d;h++)X=X.slice(1).map((q,i)=>diff(X[i],q));return X}
function roots(P){const out=new Map;for(let i=0;i<P.length;i++){const [x,a,b]=P[i];if(!a||!(a%2)||!(b%2))throw Error("coefficient parity");const z=rat(-b,a);if(cmp(z,x)>=0&&cmp(z,P[i+1]?.[0]??null)<=0)out.set(z.join("/"),z);}return out;}
function compute(n,j){const R=rows(n,j,63), T=R.map(roots);const joint=[...T[0].values()].filter(z=>T.every(p=>p.has(z.join("/")))).sort(cmp);
console.log(JSON.stringify({n,j,pieces:R.map(p=>p.length),zeroCounts:T.map(p=>p.size),jointCount:joint.length,maxHeight:joint.reduce((m,z)=>Math.max(m,...z),0),small:joint.filter(z=>Math.max(...z)<=127).length,ratios:joint}));return joint;}
compute(67,5);
if(typeof process!=="undefined"&&process.argv.includes("--second"))compute(68,47);
