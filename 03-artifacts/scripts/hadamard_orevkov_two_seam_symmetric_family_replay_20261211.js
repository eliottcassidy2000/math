
const isP=n=>{if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;};

const s3=n=>{let d=0;for(;n;n=Math.floor(n/3))d+=n%3;return d;};
let checked=0;
for(let W=81;W<=2187;W*=3){
 const w=W/3;
 for(let n=8*w/3;n<W;n++)if(n%2&&n%3===1&&n%9!==1){
  let best=Infinity,pts=[];
  for(let j=0;j<=Math.floor(n/2);j++){
   let c=j+w*(s3(n-2*j)+s3(j)-s3(n));
   if(c<best){best=c;pts=[];}
   if(c===best)pts.push(j);
  }
  if(pts.length!==2||pts[1]-pts[0]!==w)throw Error("giant edge");
  checked++;
 }
}
for(const [e,h,q] of [[76,43,353],[220,131,977],[664,379,3041],[676,379,3137],[1960,1087,9161]]){
 const m=3*e/2,k=2*h-e,n=3*e+1;
 if(![h,q,n].every(isP)||q!==8*e+3-6*h||e%12!==4||!(e/2<h&&h<2*e/3))throw Error("prime fixture");
 let den=0,one=0;
 for(let j=0;j<=m;j++){
  if(j){den+=+( (3-8*e+6*(j-1))%q===0 );one+=+( (e+6+6*(j-1))%q===0 );}
  if(den!==+(j>=h)||one!==+(j>=m-k+1))throw Error("valuation thresholds");
 }
 console.log({e,n,q,h,k,m});
}
console.log({checked});
