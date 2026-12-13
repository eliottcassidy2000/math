"use strict";
let faceChecks=0,flipChecks=0,strong=0,blue=0;
const X=[1,2,3],Y=[5,6,7],a=4,n=9;
for(let mask=0;mask<512;mask++) {
  const E=(i,j)=>{if(i>j)return !E(j,i);if(i===0&&j===8)return false;
    const x=X.indexOf(i),y=Y.indexOf(j);
    return x<0||y<0||!!(mask&(1<<(3*x+y)));
  };
  if(!Array.from({length:n-1},(_,i)=>E(i,i+1)).every(Boolean)||!E(8,0)) throw mask;
  strong++;
  let b=true;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++) if(E(i,j)!==E(8-j,8-i)) b=false;
  if(b)blue++;
  const C=(i,j)=>j===i+1||i>j+1&&E(j,i)||j>i+1&&!E(i,j);
  if(!C(7,0)||!C(8,1))throw mask;
  for(let set=0;set<8;set++){
    let fast=false,literal=false;
    for(const y of Y){
      const S=X.filter((x,i)=>set&(1<<i)),V=[a,y,...S];
      if(S.every(x=>E(x,y)))fast=true;
      let cyclic=false;
      for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++)for(let k=j+1;k<V.length;k++){
        const u=V[i],v=V[j],w=V[k];
        if(E(u,v)&&E(v,w)&&E(w,u)||E(v,u)&&E(w,v)&&E(u,w))cyclic=true;
      }
      if(!cyclic)literal=true;
    }
    if(fast!==literal)throw [mask,set];faceChecks++;
  }
  const F=(m,j)=>X.reduce((f,x,h)=>m&(1<<(3*h+j))?f|(1<<h):f,0);
  for(let i=0;i<9;i++){
    if((F(mask,i%3)^F(mask^(1<<i),i%3))!==(1<<Math.floor(i/3)))throw [mask,i];
    flipChecks++;
  }
}
console.log({strong,blue,black:512-blue,faceChecks,flipChecks});
