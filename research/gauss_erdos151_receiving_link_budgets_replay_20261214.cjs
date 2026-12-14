// Replays arithmetic budgets and link-shape restrictions, not the theorem by enumeration.
function req(q,s){if(!q)throw Error(s)}
let rows=0,minGap=Infinity;
for(let d=8;d<=200;d++){
 const u=Math.floor(d*d/2)-d-1;
 for(let k=1;k<=2;k++){
  const q=d-k;
  req(2*(u-(2-k))>q*(d-1)-2*Math.ceil(q/2),'free endpoint '+d);
 }
 for(let b=0;b<=2;b++)for(let D=b?1:0;D<=6;D++)for(let E=b;E<=6;E++)for(let excess=0;excess<=3;excess++){
  if(D+E+2*excess>2+2*b)continue;
  req(excess<=1,'surplus');
  if(excess===0&&d%2){req(D+E<d-1,'uncrowded odd P3');continue;}
  if(excess===1){
   req(D<=2&&E-b<=1,'receiver budget');
   req(D+E<d-1,'crowded P3');
   const R=d%2?(5*d-13)/2:2*d-5;
   req(u-E-R>d-3,'crowded sender');
   minGap=Math.min(minGap,u-E-R-(d-3));
  }else{
   req(D<=4&&u-E>2*(d-3),'matching sender');
   minGap=Math.min(minGap,u-E-2*(d-3));
  }
  rows++;
 }
}
console.log(JSON.stringify({rows,minGap,range:[8,200]}));
