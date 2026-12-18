// Exhaust the minimum odd Sylow boards for p=3, k=1,2,3.
function certify(p,k){
 const r=k+1, digits=i=>Array.from({length:r},(_,j)=>Math.floor(i/(p**j))%p);
 const vectors=Array.from({length:p**r},(_,i)=>digits(i));
 const normals=vectors.filter(v=>v.find(x=>x)!==undefined&&v.find(x=>x)===1);
 const dot=(x,y)=>x.reduce((s,z,j)=>s+z*y[j],0)%p;
 const hm=normals.map(v=>vectors.filter(x=>dot(v,x)===0));
 const assert=b=>{if(!b)throw Error("certificate");};
 assert(normals.length===(p**r-1)/(p-1));
 assert(vectors.filter(x=>normals.every(v=>!dot(v,x))).length===1);
 // Every hyperplane fixes precisely its named p-point carrier and the mark.
 for(const h of hm)assert(normals.filter(v=>h.every(x=>!dot(x,v))).length===1);
 const n=1+p*normals.length;
 const ladder=Array.from({length:4},(_,i)=>1+p**(i+1)*Math.ceil(normals.length/p**i));
 return {p,k,n,ladder};
}
for(let k=1;k<=3;k++)console.log(certify(3,k));