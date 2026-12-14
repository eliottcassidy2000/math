const abs=Math.abs;
function N(x,A,B,r){
 const y=[A,B,r], h=y.map(abs);let n=4*h.reduce((s,t)=>s+t,0);
 for(let mask=0;mask<8;mask++){
  let v=x;for(let j=0;j<3;j++)if(mask>>j&1)v+=y[j];
  let M=abs(v);for(let j=0;j<3;j++)if(mask>>j&1)M=Math.max(M,abs(v-y[j])+h[j]);
  n+=M;
 }return n;
}
let checked=0;
for(let r=7;r<=50;r++){
 let hit=[];
 for(const A of [-9,-6,-3,3,6,9])for(const B of [-5,5])for(let x=-19;x<=19;x++){
  const L=2*(abs(A)+abs(B))+abs(x)+abs(x+A)+abs(x+B)+abs(x+A+B);
  if(L>39)continue;
  checked++;
  const n=N(x,A,B,r);
  if(n%4===2&&n<=8*r+78)hit.push({x,A,B,n});
 }
 if(JSON.stringify(hit)!==JSON.stringify([{x:-6,A:3,B:5,n:8*r+78}]))throw Error(JSON.stringify([r,hit]));
}
console.log({checked});
