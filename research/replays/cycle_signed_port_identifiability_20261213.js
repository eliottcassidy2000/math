"use strict";
// All labeled cycles and signed subsets at n=4,5,6; no dependencies.
console.log((()=>{
function* perms(a){if(!a.length)yield [];else for(let i=0;i<a.length;i++)for(const p of perms(a.filter((_,j)=>j!==i)))yield [a[i],...p];}
const out=[];
for(let n=4;n<=6;n++){const f=Array.from({length:1<<n},()=>[new Map(),new Map()]);
const at=(w,i)=>w[(i+n)%n], has=(m,v)=>!!(m&(1<<v));let c=0;
for(const p of perms(Array.from({length:n-1},(_,i)=>i+1))){
 if(p[0]>p.at(-1))continue; c++;const w=[0,...p], xs=[];
 for(let a=0;a<(1<<n);a++){const x=Array(n).fill(0);for(let i=0;i<n;i++){const v=has(a,i)?1:-1;x[w[i]]+=v;x[at(w,i+1)]-=v;}xs.push(x);}
 for(let m=0;m<(1<<n);m++){
  const hist=new Map, pieces=[];const k=w.filter(v=>has(m,v)).length;
  if(k>=2)for(let i=0;i<n;i++)if(has(m,w[i])){let j=i+1,mid=[];while(!has(m,at(w,j))){mid.push(at(w,j));j++;}pieces.push([w[i],at(w,j)].sort().join("")+":"+mid.sort().join(""));}
  const structure=pieces.sort().join("|");
  for(const x of xs){const key=x.map((v,i)=>has(m,i)?v/2+1:Math.abs(v)/2).join("");hist.set(key,(hist.get(key)??0)+1);}
  const law=[...hist].sort((a,b)=>a[0].localeCompare(b[0])).map(([k,v])=>k+":"+v).join("|");
  const [st,la]=f[m];if(st.has(structure)&&st.get(structure)!==law||la.has(law)&&la.get(law)!==structure)throw Error("mismatch");st.set(structure,law);la.set(law,structure);
 }
}
out.push([n,c,c*(1<<n)]);
}
return out;
})());
