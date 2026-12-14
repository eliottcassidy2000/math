// Replay the finite arithmetic ranges of the analytic proof, not graph enumeration.
function ok(v,k){if(!v)throw Error(k)}
let checks=0;
for(let d=8;d<=200;d++){
 const u=Math.floor(d*d/2)-d-1;
 for(let k=1;k<=d;k++){
  const q=d-k, diff=2*(u+k-3)-(q*(d-1)-2*Math.ceil(q/2));
  ok(diff>0||(diff===0&&d===9&&k===1),'endpoint '+[d,k]);checks++;
 }
 for(let c=0;c<=3;c++) for(let D=c?1:0;D<=8;D++)for(let E=c;E<=8;E++)for(let k=0;k<=4;k++){
  if(D+E+2*k>2+2*c)continue;
  ok(k<=2,'link surplus');
  if(k===0&&d%2){if(D+E<d-1)continue;ok(d===9&&D>=1&&u-E-(d-3)>d-2,'odd minimum');}
  if(k===0&&d%2===0){ok(D<=5&&u-E>(D>=4?3:2)*(d-2),'even minimum');}
  if(k===1){
   ok(D<=3&&E<=5&&E-c<=2,'receiver');
   const tree=d%2?(5*d-13)/2:2*d-5;
   ok(u-E-tree>d-2,'tree sender');
   if(d%2)ok(u-E-(3*d-9)/2>2*(d-2),'triangle sender');
  }
  if(k===2){const R=d%2?(5*d-15)/2:2*d-6;ok(c===3&&D===1&&E===3&&u-E-R>d-2,'double surplus');}
  checks++;
 }
}
console.log(checks);
