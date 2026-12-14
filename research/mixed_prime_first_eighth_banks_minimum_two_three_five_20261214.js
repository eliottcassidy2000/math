const abs=Math.abs;
function check(r){
const cap=8*r+77;
const dims=[5,4,3,3];
let candidates=0, histogram={}, first=Infinity, wins=[];
for(const c of [-5,5])for(const w of [-6,0,6])
for(let a2=-18;a2<=18;a2+=2)for(let a3=-16;a3<=16;a3+=4)for(let a4=-16;a4<=16;a4+=8)
for(let b2=-18;b2<=18;b2+=3)for(let b3=-18;b3<=18;b3+=9){
 const E=abs(a2)+abs(a2+w)+2*abs(a3)+2*abs(a4)+abs(b2)+abs(b2+w)+2*abs(b3)+abs(w);
 if(2*E+40>cap-8*r)continue;
 for(let x=-38;x<=38;x++){
  const g=a2+a3+a4,h=b2+b3;
  const F=[[x,-x-h,b2,b3],[-x-g,x+g+h+w,-b2-w,-b3],[a2,-a2-w,w,0],[a3,-a3,0,0],[a4,-a4,0,0]];
  if(!F.slice(2).some(row=>row.some(Boolean))||!F.some(row=>row.slice(2).some(Boolean)))continue;
  const B=F.map((row,i)=>row.map((v,j)=>{
    const d=i<2&&j<2?c*(-1)**(i+j):0;
    return [v,-v-d,d];
  }));
  const mass=B.flat(2).reduce((a,b)=>a+abs(b),0);
  if(mass>cap-8*r)continue;
  candidates++;
  const A=B.map((row,i)=>row.map((col,j)=>col.map((v,k)=>{
    const d=i<2&&j<2&&k<2?r*(-1)**(i+j+k):0;
    return [v,-v-d,d];
  })));
  let N=0;
  for(let i=0;i<5;i++)for(let j=0;j<4;j++)for(let k=0;k<3;k++)for(let l=0;l<3;l++){
   let S=0,T=0,U=0,V=0;const wgt=A[i][j][k][l];
   for(let z=0;z<i;z++)S+=A[z][j][k][l];
   for(let z=0;z<j;z++)T+=A[i][z][k][l];
   for(let z=0;z<k;z++)U+=A[i][j][z][l];
   for(let z=0;z<l;z++)V+=A[i][j][k][z];
   N+=Math.max(abs(S)+abs(S+wgt),abs(T)+abs(T+wgt),abs(U)+abs(U+wgt),abs(V)+abs(V+wgt));
  }
  if(N<=2*cap){histogram[N]=(histogram[N]??0)+1;
    if(N%4===2){if(N<first){first=N;wins=[]}if(N===first)wins.push({c,F});}
  }
 }
}
return {r,candidates,histogram,first,wins};
}
const results=[7,11].map(check);
for(const a of results)if(a.candidates!==176||a.first!==16*a.r+154||a.wins.length!==1||a.wins[0].c!==5||a.wins[0].F[0][0]!==-1)throw Error(JSON.stringify(a));
console.log(results);
