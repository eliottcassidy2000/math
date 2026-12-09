"use strict";
const R=n=>Array.from({length:n},(_,i)=>i),V=R(5).flatMap(i=>R(5).slice(i+1).map(j=>[i,j]));
const adj=(i,j)=>V[i].every(x=>!V[j].includes(x)),E=R(10).flatMap(i=>R(10).slice(i+1).filter(j=>adj(i,j)).map(j=>i+"-"+j));
const C=[];function paths(a){if(a.length===5){if(adj(a[4],a[0])&&a[1]<a[4])C.push(a);return;}
 for(const v of R(10))if(v>a[0]&&!a.includes(v)&&adj(a.at(-1),v))paths([...a,v]);}
for(const i of R(10))paths([i]);
const ek=(a,b)=>[Math.min(a,b),Math.max(a,b)].join("-");
const use=C.map(c=>c.map((a,i)=>E.indexOf(ek(a,c[(i+1)%5]))));
const systems=[];for(let z=0;z<1<<C.length;z++){let u=E.map(()=>0),S=[];for(let j=0;j<C.length;j++)if(z>>j&1){S.push(j);for(const e of use[j])u[e]++;}if(u.every(x=>x===2))systems.push(S);}


const eq=(a,b,m)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(m+": "+JSON.stringify([a,b]));};
eq(systems,[[0,3,5,7,9,10],[1,2,4,6,8,11]],"two pentagonal face systems");
const K=systems[0].map(i=>systems[1].find(j=>!use[i].some(e=>use[j].includes(e))));
const M=systems[0].concat(K).map(i=>systems[0].concat(K).map(j=>use[i].filter(e=>use[j].includes(e)).length));
eq(M,R(12).map(i=>R(12).map(j=>{const a=i%6,b=j%6;return (i<6)===(j<6)?1+4*(a===b):2*(a!==b);})),"block Gram");
const S=systems[0],root=0,nb=R(10).filter(i=>adj(0,i));
const flags=S.flatMap(i=>{
 const c=C[i],t=c.indexOf(root);
 return t<0?[]:[[i,c[(t+1)%5],c[(t+2)%5]],[i,c[(t+4)%5],c[(t+3)%5]]];
});
eq(new Set(flags.map(x=>x[2])).size,6,"root flags identify all six pins");
const s=i=>flags.findIndex((x,j)=>x[0]===flags[i][0]&&j!==i);
const t=i=>flags.findIndex((x,j)=>x[1]===flags[i][1]&&j!==i);
let ring=[],i=0;for(let j=0;j<6;j++){ring.push(i);i=j%2?t(i):s(i);}
eq([new Set(ring).size,i],[6,0],"marked flag hexagon");
for(let j=0;j<6;j++){
 eq(adj(flags[j][2],flags[s(j)][2]),true,"within-face pin matching is an edge");
 eq(adj(flags[j][2],flags[t(j)][2]),false,"same-branch pin comparison is not an edge");
}
const pin=flags.map(x=>x[2]);
for(let j=0;j<6;j++){
 const a=pin[j],b=pin[t(j)];
 if(pin.some(c=>adj(a,c)&&adj(c,b)))throw Error("same-branch pins should be opposite within last-layer hexagon");
}
const swap=x=>x===0?1:x===1?0:x;
const vp=V.map(p=>{const q=p.map(swap).sort();return V.findIndex(x=>x.join("")===q.join(""));});
const cset=c=>c.slice().sort((a,b)=>a-b).join(",");
eq(systems[0].map(i=>cset(C[i].map(x=>vp[x]))).sort(),systems[1].map(i=>cset(C[i])).sort(),"arithmetic deck swap switches hemispheres");
const reps=(N)=>{let out=[];for(let a=1;a*a<N/2;a++){const b=Math.floor(Math.sqrt(N-a*a));if(b*b+a*a===N)out.push([a,b]);}return out;};
eq(reps(65),[[1,8],[4,7]],"the two old Gaussian orientations");
eq(reps(325),[[1,18],[6,17],[10,15]],"one repeated support adds an imprimitive point but no third primitive sheet");
console.log("PASS: Petersen face Gram, rooted flag hexagon, odd deck action, and Gaussian repeated-packet example.");
