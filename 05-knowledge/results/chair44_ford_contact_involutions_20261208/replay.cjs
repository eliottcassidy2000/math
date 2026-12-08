
"use strict";
// Run: node replay.cjs path/to/pinned_candidate_certificate.json
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
const inv=g=>{const [[p,s],v]=g, Q=[],S=[],V=[];p.forEach((j,i)=>{Q[j]=i;S[j]=s[i];V[j]=-s[i]*v[i];});return [[Q,S],V];};
const key=JSON.stringify;
function orbit(set){
 const K=new Set(set.map(x=>key(x)));
 eq(K.size,set.length);
 let f=0;
 for(const g of set){const h=inv(g);eq(K.has(key(h)),true);eq(key(inv(h)),key(g));if(key(g)===key(h))f++;}
 return [set.length,f,(set.length-f)/2,(set.length+f)/2];
}
function run(x){
 eq(orbit(x.legal_contacts),[44,4,20,24]);eq(orbit(x.contact_states),[30,4,13,17]);
 const par=x.macro_legal.map(([O,v])=>{eq(v.every(x=>x%2===0),true);return [O,v.map(y=>y/2)];});
 eq(par.map(x=>key(x)).sort(),x.legal_contacts.map(x=>key(x)).sort());
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 for(let p of [2,3,5,7,11])for(let h=2;h<=4;h++)for(let r=1;r<=h;r++){
   let actual=0,n=p**h,m=p**r;
   for(let k=0;k<n;k++)if(gcd(k,m)*gcd(k+1,m)===m)actual++;
   eq(actual,2*p**(h-r));
 }
 let E=[],coarse=[];
 for(let j=0;j<11;j++)for(let side=0;side<2;side++){
   const k=11*j+(side?10:0),old=gcd(k,121)*gcd(k+1,121)===121;
   coarse.push([j,side,old]);
   for(let e=0;e<2;e++)E.push([j,side,e,old]);
 }
 eq([coarse.length,coarse.filter(x=>x[2]).length,E.length,E.filter(x=>x[3]).length],[22,2,44,4]);
 const R=new Set(E.map(([j,s,e])=>11*(2*s+e)+j));eq(R.size,44);eq(Math.max(...R),43);
 console.log("PASS: Chair inverse orbits, exact parent rescale, Ford depth marks and the 44→22 map");
}
if(typeof process!=="undefined"&&process.argv[2])run(JSON.parse(require("node:fs").readFileSync(process.argv[2],"utf8")));
