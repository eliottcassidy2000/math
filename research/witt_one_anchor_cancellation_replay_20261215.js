// Run with node. Exhaustive anchor, signed 2x2 and CRT checks.
const gcd=(a,b)=>b?gcd(b,a%b):a;
const div=(n,d)=>n%d===0;
let anchor=0,corner=0,crt=0;
for(let a=1;a<=30;a++) for(let seed=0;seed<100;seed++) {
  const x=[0,...Array.from({length:120},(_,k)=>((k*k+seed*(k+1)+seed*seed)%23)-11)];
  const b=new Map(),K=new Map();
  for(let d=1;d<x.length;d++){
    const h=gcd(d,a),j=d/h;
    b.set(j,(b.get(j)||0)+h*x[d]);
    K.set(j,(K.get(j)||0)+h*Math.max(0,-x[d]));
    if(!div(a*j,d)) throw Error("fiber");
  }
  for(let n=1;n<=40;n++){
    let g=0,lift=0,G=0,B=0;
    for(let d=1;d<x.length;d++){
      if(div(n,d)) g+=d*x[d];
      if(div(n*a,d)) lift+=d*x[d];
    }
    for(let j=1;j<=n;j++) if(div(n,j)){
      G+=j*(b.get(j)||0);B+=j*(K.get(j)||0);
    }
    if(g<-B||g>G+B||G!==lift) throw Error("ghost");
    anchor++;
  }
}
for(const [p,q] of [[2,3],[3,5],[3,7],[5,7]]) for(let M=0;M<=65;M++)
for(let R=0;R<=M;R+=p)for(let C=0;C<=M;C+=q){
 const L=Math.max(0,R+C-M), U=Math.min(R,C);
 let exists=false;
 for(let k=0;k*p*q<=M;k++) {
   const x=k*p*q;
   if([M-R-C+x,R-x,C-x,x].every(v=>v>=0)) exists=true;
 }
 if(exists!==(Math.ceil(L/(p*q))*p*q<=U)) throw Error("corner");
 corner++;
}
for(const P of [3,5,7,15,21,35,105,165,385,1155]){
 for(let g=-2*P;g<=2*P;g++) if(div(2*g+1,P)){
 if(Math.abs(g)<(P-1)/2) throw Error("centering");
 crt++;
 }
}
console.log({anchor,corner,crt});
