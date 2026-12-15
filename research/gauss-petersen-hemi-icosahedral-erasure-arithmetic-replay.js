'use strict';
const assert=require('node:assert/strict');
const F="356 245 126 134 146 234 125 135 236 456".split(" ").map(s=>Array.from({length:6},(_,i)=>+s.includes(i+1)));
const V=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)V.push([i,j]);
const perms=a=>!a.length?[[]]:a.flatMap((x,i)=>perms(a.filter((y,k)=>k!==i)).map(p=>[x,...p]));
const G=perms([0,1,2,3,4]).filter(p=>p.flatMap((x,i)=>p.slice(i+1).filter(y=>y<x)).length%2===0);
const orbits=new Set(G.map(p=>V.reduce((s,[a,b],i)=>s+((61>>i)&1)*(1<<V.findIndex(([c,d])=>c===Math.min(p[a],p[b])&&d===Math.max(p[a],p[b]))),0)));
const chosen=new Set([220,358,425,570,707,789]);
function det(A){return !A.length?1:A[0].reduce((s,x,i)=>s+(i%2?-1:1)*x*det(A.slice(1).map(r=>r.filter((_,j)=>j!==i))),0);}
function rank(A,p){A=A.map(x=>x.map(t=>(t%p+p)%p));let s=0;for(let j=0;j<6;j++){let i=A.findIndex((x,i)=>i>=s&&x[j]);if(i<0)continue;[A[s],A[i]]=[A[i],A[s]];let q=1;while(q*A[s][j]%p!==1)q++;for(let k=s+1;k<A.length;k++){let v=A[k][j]*q%p;A[k]=A[k].map((x,i)=>(x+p*p-v*A[s][i])%p);}s++;}return s;}
const E=m=>V.filter((_,i)=>m>>i&1), minors=Array(1024),d={0:0,3:0,6:0,9:0}, counts=[0,0,0,0];
for(let m=0;m<1024;m++)if(E(m).length===4){const x=Math.abs(det(F.filter((_,i)=>!(m>>i&1))));minors[m]=x;d[x]++;}
for(let m=0;m<1024;m++){
 const ss=E(m),k=ss.length,deg=V.slice(0,5).map((_,i)=>ss.filter(e=>e.includes(i)).length).sort().join('');
 const left=F.filter((_,i)=>!(m>>i&1));
 const tri=ss.some(e=>ss.some(f=>f!==e&&f.includes(e[0])&&ss.some(g=>g!==e&&g!==f&&g.includes(e[1])&&g.includes(f.find(x=>x!==e[0])))));
 const rat=deg==='02222'||(deg==='11222'&&tri);
 if(k<=3){const bad=rank(left,2)<6;assert.equal(bad,k===3&&deg==='00222');counts[0]+=+bad;}
 if(k<=5){const bad=rank(left,3)<5;assert.equal(bad,k===5&&(chosen.has(m)||orbits.has(m)));counts[1]+=+bad;}
 if(k<=4){const bad=rank(left.map(r=>r.slice(0,5).concat(1)),3)<6;assert.equal(bad,k===4&&(rat||deg==='11114'));counts[2]+=+bad;}
 if(k===4){assert.equal(minors[m]===0,rat);counts[3]+=+(minors[m]===0);}
 if(k===3)assert(minors.some((v,e)=>v&&(e&m)===m));
}
assert.deepEqual(d,{0:25,3:120,6:60,9:5});assert.deepEqual(counts,[10,36,30,25]);
console.log({maximalMinors:d,minimalFailureCounts:counts});