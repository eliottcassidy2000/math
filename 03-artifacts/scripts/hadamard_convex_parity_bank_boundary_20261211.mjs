import assert from 'node:assert/strict';
function ellipse(R,a,b){
 const w=y=>Math.floor(a*Math.sqrt(Math.max(0,R*R-(y/b)**2)));
 let N=0,P=0,pred=4*Math.hypot(a,b)*R,U=0;
 for(let y=-b*R;y<=b*R;y++) {
  const x=w(y),m=Math.abs(y)<b*R?Math.min(x-1,w(Math.abs(y)+1)):-1;
  N+=2*x+1; P+=2*x+1-Math.max(0,2*m+1);
 }
 for(let xs=0;xs<=1;xs++)for(let ys=0;ys<=1;ys++){
  let delta=0;
  for(let y=ys;y<b*R;y++){
   const x=Math.min(w(y)-1,w(y+1));
   if(x>=xs&&((x-xs)&1)===0)delta+=((xs+y)&1)?-1:1;
  }
  U+=Math.abs(delta);
 }
 const exits=4*((a+b)*R+1);
 return {R,a,b,N,P,U,boundaryError:P-pred,bankBoundary:(exits-P+U)/(2*R),constant:2*(a+b-Math.hypot(a,b))};
}
for(const [a,b] of [[1,1],[2,1],[5,2]])for(const R of [100,1000,10000,100000]){
 const r=ellipse(R,a,b);assert.ok(Math.abs(r.boundaryError)<13);
 console.log(r);
}