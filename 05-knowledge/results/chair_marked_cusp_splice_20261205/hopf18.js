// Exact 3↔3 Pachner / Hopf / clutching fixture; run with node replay.js.
const check=(b,s)=>{if(!b)throw Error(s);};
const sort=a=>[...a].sort((x,y)=>x-y);
const key=a=>sort(a).join(",");
const faces=(a)=>a.map((_,j)=>a.filter((__,i)=>i!==j));
function boundary(F){
 const s=new Map;
 for(const f of F)for(const r of faces(f)){const k=key(r);if(s.has(k))s.delete(k);else s.set(k,sort(r));}return s;
}
function closure(F){
 const C=Array.from({length:F[0].length},()=>new Set);
 for(const f of F)for(let k=1;k<1<<f.length;k++){const x=f.filter((_,i)=>k>>i&1);C[x.length-1].add(key(x));}
 return C.map(x=>x.size);
}
function join(A,B){return A.flatMap(a=>B.map(b=>sort([...a,...b])));}
function torusSplice(){
 const C=[[0,1],[0,2],[1,2]], D=[[0,1,2]];
 const vertex=(i,j)=>4*i+j;
 function product(L,R){const out=[];
 for(const f of L)for(const g of R)for(let k=0;k<3;k++){let i=0,j=0,p=[vertex(f[0],g[0])];for(let h=0;h<3;h++){
  if((f.length===2)===(h===k))i++;else j++;
  p.push(vertex(f[i],g[j]));
 }out.push(sort(p));}return out;}
 const A=product(D,C),B=product(C,D),ba=boundary(A),bb=boundary(B);
 check(A.length===9&&B.length===9&&ba.size===18&&bb.size===18&&[...ba.keys()].every(k=>bb.has(k)),'matching grids');
 check(boundary([...A,...B]).size===0,'closed Hopf gluing');
 check(new Set([...A,...B].map(key)).size===18,'distinct facets');
 check([...new Set(A.flatMap(f=>faces(f).map(key)))].filter(k=>B.some(f=>faces(f).some(g=>key(g)===k))).length===18,'no extra intersection');
 check([...ba.values()].every(t=>ba.has(key(t.map(x=>vertex(x%4,x>>2))))),'grid swap simplicial');
 return {A,B,boundary:[...ba.values()],meridianA:[0,4,8],meridianB:[0,1,2],boundaryCoordinateSwap:'4*i+j -> 4*j+i',closedFacetCount:A.length+B.length};
}

const result=torusSplice();console.log(JSON.stringify({...result,f_vector:closure([...result.A,...result.B])},null,2));