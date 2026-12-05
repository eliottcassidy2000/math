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
function oneFaceSwap(){
 const A=[0,1,2], B=[3,4,5], BA=faces(A), BB=faces(B);
 const land=join(BA,BB),left=join([A],BB),right=join(BA,[B]);
 const target=[0,1,2,3,4], edge=land[0], extra=[6,7,8,9], rest=land.slice(1), collar=[];
 check(String(closure(land))==='6,15,18,9','join f-vector');
 check([...boundary(left).keys()].every(k=>boundary(right).has(k))&&boundary(left).size===9&&boundary(right).size===9,'boundary');
 check(new Set([...left,...right].map(key)).size===6,'six slots');
 // Triangulate outer ∂Δ3 × I around the small inner tetrahedron.
 for(let r=0;r<4;r++){
   const ids=[0,1,2,3].filter(i=>i!==r);
   for(let k=0;k<3;k++)collar.push([...ids.slice(0,k+1).map(i=>edge[i]),...ids.slice(k).map(i=>extra[i])]);
 }
 const refined=[...rest,...collar,extra];
 check(boundary(refined).size===0,'refined S3 closed');
 const map=Array.from({length:10},(_,i)=>i<6?4:i-6);
 check(refined.every(t=>new Set(t.map(x=>map[x])).size<=4),'simplicial map');
 check(refined.filter(t=>key(t.map(x=>map[x]))==="0,1,2,3").length===1,'degree witness');
 check(land.flatMap(t=>faces(t)).every(s=>s.every(x=>map[x]===4)),'original 2-skeleton fixed');
 return {left,right,commonBoundary:land,numberOfRefinedTetrahedra:refined.length,refinedBoundary:refined,clutchVertexMap:map,targetBoundary:faces(target)};
}
function torusSplice(){
 const C=[[0,1],[0,2],[1,2]], D=[[0,1,3],[0,2,3],[1,2,3]];
 const vertex=(i,j)=>4*i+j;
 function product(L,R){const out=[];
 for(const f of L)for(const g of R)for(let k=0;k<3;k++){let i=0,j=0,p=[vertex(f[0],g[0])];for(let h=0;h<3;h++){
  if((f.length===2)===(h===k))i++;else j++;
  p.push(vertex(f[i],g[j]));
 }out.push(sort(p));}return out;}
 const A=product(D,C),B=product(C,D),ba=boundary(A),bb=boundary(B);
 check(A.length===27&&B.length===27&&ba.size===18&&bb.size===18&&[...ba.keys()].every(k=>bb.has(k)),'matching grids');
 check(boundary([...A,...B]).size===0,'closed Hopf gluing');
 check([...ba.values()].every(t=>ba.has(key(t.map(x=>vertex(x%4,x>>2))))),'grid swap simplicial');
 return {A,B,boundary:[...ba.values()],meridianA:[0,4,8],meridianB:[0,1,2],boundaryCoordinateSwap:'4*i+j -> 4*j+i',closedFacetCount:A.length+B.length};
}
function quaternionControl(){
 const i=[0,1,0,0], j=[0,0,1,0];
 const mul=([a,b,c,d],[e,f,g,h])=>[a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e];
 const inv=([a,b,c,d])=>[a,-b,-c,-d];
 const stats=[[i,j,i],[i,i,j]].map(([X,Y,Z])=>{
  const seam=mul(X,Z), H=mul(seam,inv(Y));check(String(mul(H,Y))===String(seam),'Bianchi');
  return {face_SU3:[X,Z,Y,H].map(a=>2*a[0]+1),seam_SU3:2*seam[0]+1};
 });
 check(String(stats[0].face_SU3)==='1,1,1,1'&&String(stats[1].face_SU3)==='1,1,1,1'&&stats.map(x=>x.seam_SU3).join()==='-1,1','witness');
 return stats;
}
const answer={patch:oneFaceSwap(),markedTorus:torusSplice(),gauge:quaternionControl()};
console.log(JSON.stringify(answer,null,2));