'use strict';
function cap(w,p){const z=[p];for(const e of w)z.push(Math.abs(z.at(-1)-e));let lo=z.at(-1),hi=lo;for(let i=w.length-1;i>=0;i--){const e=w[i],q=z[i]&1;const a=[[Math.max(q,e-hi),e-lo],[Math.max(q,e+lo),e+hi]].filter(([l,h])=>l<=h).sort((x,y)=>x[0]-y[0]);if(a.length===2&&a[1][0]<=a[0][1]+2){[lo,hi]=[a[0][0],Math.max(a[0][1],a[1][1])];}else{const chk=a.find(([l,h])=>l<=z[i]&&z[i]<=h);if(!chk)throw Error("missing");[lo,hi]=chk;}}return hi}
let n=0;
function test(w){
 for(let p=0;p<2;p++){
   const fold=x=>w.reduce((a,e)=>Math.abs(a-e),x);
   let u=p; for(let h=p+2;h<200;h+=2){if(fold(h)!==fold(p))break;u=h;}
   if(cap(w,p)!==u)throw Error(w+' '+p);n++;
 }
 if(w.length<5)for(let e=0;e<=7;e++)test([...w,e]);
}
test([]);console.log({n,orderExample:[cap([3,2],0),cap([2,3],0)]});
