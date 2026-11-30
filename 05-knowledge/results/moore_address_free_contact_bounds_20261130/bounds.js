const assert=require('node:assert/strict');
function bounds(cap){
 let vertices=Infinity,edges=Infinity;
 for(let m=1;m<=cap;m++){
  const s=Math.max(1+m*(58-m),1+2*m,1+(57-m)**2,m===56?114:0);
  vertices=Math.min(vertices,s);edges=Math.min(edges,Math.ceil((s+m-1)/2));
 }
 return [vertices,edges];
}
assert.deepEqual(bounds(57),[114,85]);
assert.deepEqual(bounds(55),[166,110]);
console.log("Exact arithmetic screens passed");
