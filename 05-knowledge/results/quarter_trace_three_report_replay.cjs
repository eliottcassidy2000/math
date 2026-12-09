"use strict";
const ck=(ok,msg)=>{if(!ok)throw Error(msg);};
const eq=(a,b,msg)=>ck(JSON.stringify(a)===JSON.stringify(b),msg+" "+JSON.stringify([a,b]));
const mod=(x,m)=>(x%m+m)%m, f=x=>x*x*x-x*x-10*x+8, F=x=>(x*x-x-6)/2;
const ap=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,j)=>(a[j]||0)+(b[j]||0));
const sp=(a,k)=>a.map(x=>x*k);
const mp=(a,b)=>a.reduce((z,x,i)=>ap(z,[...Array(i).fill(0),...sp(b,x)]),[]);
function rem(a,b){let v=a.slice();for(let i=v.length-1;i>=b.length-1;i--){const x=v[i];for(let j=0;j<b.length;j++)v[i-b.length+1+j]-=x*b[j];}return v.slice(0,b.length-1);}
const q=[-6,-1,1], split=[0,-9,0,1], other=[8,-10,-1,1], q2=mp(q,q),q3=mp(q2,q);
eq(rem(ap(q3,sp(q,-36)),split),[0,0,0],"split stable");
eq(rem(ap(ap(ap(q3,sp(q2,-2)),sp(q,-40)),[64]),other),[0,0,0],"other stable");
for(const [P,s] of [[split,0],[other,1]])eq(rem(ap(ap(q2,sp(q,2)),[-24-8*s,8]),P),[0,0,0],"three report sum");
const roots=[-3,0,3];eq(roots.map(F),[3,-3,0],"split cycle");
eq(roots.map(f),[2,8,-4],"cross branch resultant evaluations");
const det=A=>A.length===1?A[0][0]:A[0].reduce((s,x,j)=>s+(-1)**j*x*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0);
const A=[[8,0,0],[-1,-1,-9],[-1,-1,-1]];
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
let d=0;for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)for(let k=0;k<3;k++)for(let l=k+1;l<3;l++)d=gcd(d,A[i][k]*A[j][l]-A[i][l]*A[j][k]);
eq([A.flat().reduce(gcd,0),d,Math.abs(det(A))],[1,8,64],"Smith overlap");
const simple=Array.from({length:128},(_,i)=>2*i+1).filter(x=>mod(f(x),256)===0);
eq(simple,[207],"unique odd Hensel root at depth eight");
const odd=simple[0], oth=mod(F(odd),128), last=mod(F(oth),64);
eq([odd,oth,last].map(x=>x%16),[15,6,12],"2-adic companion residue cycle");
const rows=[...roots.map(x=>[x,F(x),F(F(x)),0]),[15,6,12,1],[6,12,15,1],[12,15,6,1]];
const sets=k=>{const D={};for(const row of rows){const v=row.slice(0,k).map(x=>mod(x,2)).join("");(D[v]??=[]).push(row);}return Object.entries(D).sort();};
eq(sets(3).map(([k,v])=>[k,v.length]),[["001",1],["010",1],["011",1],["100",1],["101",1],["110",1]],"one report for each nonconstant word");
eq(sets(2).map(([k,v])=>[k,v.length]),[["00",1],["01",2],["10",2],["11",1]],"two ambiguous two-report fibers");
for(const [k,v] of sets(2))if(v.length===2)eq(gcd(v[0][0]-v[1][0],v[0][1]-v[1][1])%4,2,"only one congruence bit per pair");
const disc=(a,b,c)=>a*a*b*b-4*b*b*b-4*a*a*a*c-27*c*c+18*a*b*c;
eq([disc(0,-9,0),disc(-1,-10,8)],[2916,3844],"cubic discriminants");
eq([f(21)%31,Math.floor(f(21)/31)%31,(3*21**2-2*21-10)%31,(3*21-1)%31],[0,30,0,0],"Eisenstein prime 31");
const n=3,E=(i,j)=>Array.from({length:n},(_,a)=>Array.from({length:n},(_,b)=>+(a===i&&b===j)));
const mul=(A,B)=>A.map((r,i)=>r.map((_,j)=>r.reduce((s,x,k)=>s+x*B[k][j],0)));
const tr=A=>A.reduce((s,r,i)=>s+r[i],0);
for(let i=0;i<n;i++)for(let k=0;k<n;k++) {
 const j=(i+1)%n;
 eq(tr(mul(mul(E(j,i),E(k,k)),E(i,j))),+(i===k),"closed witness isolates a seam bit");
}
console.log("PASS: branch resultant, two independent Smith depths, six normalized reports, and seam trace probes.");
