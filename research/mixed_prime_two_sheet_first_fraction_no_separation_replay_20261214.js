const prime=x=>{for(let d=2;d*d<=x;d++)if(x%d===0)return false;return x>1;};
const cost=A=>{
 let c=[0,0,0],tot=0;
 for(const row of A){let r=0;for(let j=0;j<3;j++){
  let x=row[j];tot+=Math.max(Math.abs(r)+Math.abs(r+x),Math.abs(c[j])+Math.abs(c[j]+x));
  r+=x;c[j]+=x;
 }}return tot;
};
let pairs=0,arrays=0,close=0;
for(let p=2;p<=97;p++)if(prime(p))for(let q=p+1;q<=97;q++)if(prime(q)){
 pairs++;close+=+(q<=2*p+1);
 const K=4*(p+q)+2;let found=[];
 for(let z of [-p,p])for(let x=-p;x<=p;x++){
  const y=-z-x;if(Math.abs(x)+Math.abs(y)+Math.abs(z)!==2*p)continue;
  const B=[[x,-x-q,q],[y,-y+q,-q],[z,-z,0]];
  const N=cost(B);arrays++;
  if(N%4!==0&&N<=K)found.push([N,x,y,z]);
 }
 if(JSON.stringify(found)!==JSON.stringify([[K,-1,1-p,p]]))throw Error([p,q,found]);
}
console.log({pairs,close,arrays});
