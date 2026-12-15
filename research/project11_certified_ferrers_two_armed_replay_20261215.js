function run(){
 let rstate=31,total=0,opaque=0; function rnd(p){rstate=(Math.imul(rstate,1664525)+1013904223)>>>0;return (rstate>>>8)%p;}
 for(const p of [2,3,7,13,17]){
  const mod=a=>(a%p+p)%p, rep=(a,i)=>a[i]||0;
  function mul(a,b,n){return Array.from({length:n},(_,i)=>{let z=0;for(let j=0;j<=i;j++)z+=rep(a,j)*rep(b,i-j);return mod(z);});}
  function inv(a,n){if(!n)return [];let u=1;while(a[0]*u%p!==1)u++;const b=[u];for(let i=1;i<n;i++){let z=0;for(let j=1;j<=i;j++)z+=rep(a,j)*b[i-j];b.push(mod(-u*z));}return b;}
  for(let r=2;r<=14;r++)for(let k=0;k<20;k++){
   const anchor=Array.from({length:1+rnd(8)},()=>rnd(p));anchor[0]=1;anchor[anchor.length-1]=1;
   const P=Array.from({length:r},()=>rnd(p));P[0]=P[r-1]=1;
   let A=anchor.toReversed(), Prev=P.toReversed();
   for(let l=1;l<=r;l++)for(let j=1;j<=r;j++){
    const Q=inv(mul(anchor,P,l),l),T=inv(mul(A,Prev,j),j);
    const left=mul(inv(Q,l),inv(anchor,l),l),right=mul(inv(T,j),inv(A,j),j).toReversed();
    if(left.some((x,i)=>x!==P[i])||right.some((x,i)=>x!==P[r-j+i]))throw Error("assembly");
    if(l+j<r){let W=P.slice();W[l]=mod(W[l]+1);if(inv(mul(anchor,W,l),l).some((x,i)=>x!==Q[i])||inv(mul(A,W.toReversed(),j),j).some((x,i)=>x!==T[i]))throw Error("false collision");opaque++;}
    total++;
   }
  }
 }
 return {total,opaque};
}
console.log(run());
