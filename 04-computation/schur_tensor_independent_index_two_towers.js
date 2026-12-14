// Node.js: symbolic replay of the CRT tensor packing of residual boards.
const patch=[
 ["02.+","02.-","01.+"],["01.-","11++","10+."],
 ["11+-","11-+","10-."],["12++","12+-","11--"],
 ["12-+","20+.","22++"],["20-.","22+-","12--"],
 ["21++","21+-","21-+"],["22-+","22--","21--"],
];
const decode=z=>[z[0]+z[2],z[1]+z[3]];
const axis=[["2+","2-","1+"]];
const options=r=>["0.",...Array.from({length:r},(_,j)=>[(j+1)+"+",(j+1)+"-"]).flat()];
const tuples=lists=>lists.reduce((V,L)=>V.flatMap(x=>L.map(y=>[...x,y])),[[]]);
function build(R){
 const n=R.length;
 if(!n)return [];
 const one=R.indexOf(1);
 if(one>=0){
  const out=[];
  for(const w of tuples(R.map((r,j)=>j===one?["0."]:options(r)))){
   if(w.every(z=>z==="0."))continue;
   const x=w.slice(),y=w.slice();x[one]="1+";y[one]="1-";
   out.push([x,y,w]);
  }
  return out;
 }
 const i=R.indexOf(2),j=R.indexOf(2,i+1);
 if(i<0)return [];
 if(j<0)return axis.map(row=>row.map(z=>R.map((_,k)=>k===i?z:"0.")));
 const R0=R.map((r,k)=>k===i||k===j?0:r),out=build(R0);
 for(const w of tuples(R0.map(options)))for(const row of patch){
  out.push(row.map(token=>{const x=w.slice();[x[i],x[j]]=decode(token);return x;}));
 }
 return out;
}
function compatible(x,y,z){
 const e=[x,y,z].map(w=>+w[0]), M=Math.max(...e);
 const top=[0,1,2].filter(j=>e[j]===M);
 if(top.length===3)return true;
 return top.length===2&&(top.includes(2)?x[0]===String(M)?x[1]===z[1]:y[1]===z[1]:x[1]!==y[1]);
}
function check(R){
 const V=new Set(tuples(R.map(options)).filter(v=>v.some(z=>z!=="0.")).map(v=>v.join(",")));
 const goal=Math.floor(V.size/3),T=build(R);
 if(T.length!==goal)throw Error("wrong count "+R);
 for(const [x,y,z] of T){
  if(!x.every((t,j)=>compatible(t,y[j],z[j])))throw Error("invalid triple "+[x,y,z]);
  for(const v of [x,y,z])if(!V.delete(v.join(",")))throw Error("invalid/reused orbit");
 }
}
for(let d=1;d<=5;d++)for(const r of tuples(Array.from({length:d},()=>[0,1,2])))check(r);
