'use strict';

const W=[[[0,0,5,5,6,0],108]], E=[1,2,3,3,3,2,1];
for(let c=0;c<6;c++)for(let d=0;d<6;d++)for(let e=0;e<=6;e++)W.push([[0,0,c,d,e,1],E[e]]);
const total=W.reduce((s,[w,m])=>s+m,0);if(total!==648)throw Error(total);
const result=[];
for(const p of [2,3,5]){
 let best=Infinity;
 for(let i=0;i<p**4;i++){
  let v=[],m=i;for(let j=0;j<4;j++){v.push(m%p);m=Math.floor(m/p);}
  const missed=W.reduce((s,[w,n])=>s+(w.slice(2).reduce((a,w,j)=>a+w*v[j],0)%p===0?n:0),0);
  best=Math.min(best,missed);
 }if(best!==108)throw Error(best);result.push({p,best,total});
}
console.log(JSON.stringify(result));
