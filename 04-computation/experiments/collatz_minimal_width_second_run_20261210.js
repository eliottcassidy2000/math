"use strict";
const assert=(x,s)=>{if(!x)throw Error(s);};
let boards=0,profiles=0,steps=0;
function run(p,t,full){
 const n=p.length,Q=4*p.reduce((a,b)=>a*b,1);
 const fr=t?(n%2===0):(n%2===1);
 const D=Math.min(...p.slice(3).map((v,i)=>Q/(p[i]*p[i+1]*p[i+2]*v)*(p[i+1]-p[i])*(v-p[i+2])));
 const edges=[[0,1],[n-2,n-1],...Array.from({length:n-2},(_,i)=>[i,i+2])];
 const A=Math.min(...p.map((pi,i)=>pi===3?Infinity:edges.filter(e=>e.includes(i))
   .reduce((sum,e)=>{const j=p[e[0]===i?e[1]:e[0]];
    return sum+(fr&&e[0]===0&&e[1]===1?-1:1)*Q/(2*pi*j)*(j-2);},0)));
 const S=Q/(2*p[0]*p[2])*(p[0]-2)*(p[2]-2)+(fr?-1:1)*Q/(2*p[0]*p[1])*(p[0]-2)*(p[1]-2);
 const G=t?Q/4+(fr?-1:1)*Q/(4*p[0]*p[1])*(p[0]-2)*(p[1]-2):Q/(p[n-2]*p[n-1]);
 const expected=Math.min(D,A,S,G);
 const options=p.map(pi=>{
  const out=[];
  for(let a=1;a<pi;a++)for(let b=1;b<=pi-a;b++){
   if(a+b===pi||(!t&&(full||(a+b===pi-1&&Math.min(a,b)===1))))out.push([a,b]);
  }return out;
 });
 let best=-1,second=-1,win=null,runner=null;
 function insert(v,pay){
  if(v>best){second=best;runner=win;best=v;win=pay();}
  else if(v<best&&v>second){second=v;runner=pay();}
 }
 function perm(order,rem){
  if(rem.length){for(const i of rem)perm([...order,i],rem.filter(j=>j!==i));return;}
  const vals=[];
  function visit(j,usesThird){
   if(j<n){for(const pair of options[order[j]]){const extra=pair[0]+pair[1]<p[order[j]];
    if(!full&&usesThird&&extra)continue;vals.push(pair);visit(j+1,usesThird||extra);vals.pop();}return;}
   const scores=[];
   for(let i=0;i<n;i++){const j=(i+1)%n, pi=p[order[i]],pj=p[order[j]];
    const [a,b]=vals[i],[c,d]=vals[j];
    scores.push(t?Q/(2*pi*pj)*(a*(j===0?c:d)+b*(j===0?d:c)):Q/(pi*pj)*a*d);}
   const v=scores.reduce((a,b)=>a+b,0);
   const keep=g=>({order:order.slice(),vals:vals.slice(),g});
   insert(v,()=>keep(-1));
   for(let i=0;i<n;i++)insert(v-scores[i],()=>keep(i));
   profiles++;
  }visit(0,false);
 }perm([0],p.slice(1).map((_,i)=>i+1));
 assert(best-second===expected,"exact distinct second gap");
 const m=(t?2:1)*p.reduce((a,b)=>a*b,1);
 for(const [score,w] of [[best,win],[second,runner]]){
  const width=w.vals.map(([a,b],i)=>a+b===p[w.order[i]]?1:2);
  const B=width.reduce((a,b)=>a+b,0)+(w.g===-1?0:1);
  const base=[0];for(let i=1;i<n;i++)base[i]=base[i-1]+width[i-1]+(w.g===i-1?1:0);
  function ht(i,k){
   const [a,b]=w.vals[i], r=k%p[w.order[i]],par=t&&(k%2);
   if(r<a)return base[i]+(par?0:width[i]);
   if(r<a+b)return base[i]+(par?width[i]:0);
   return base[i]+1;
  }
  let rises=0;for(let k=0;k<m;k++)for(let i=0;i<n;i++){
   const j=(i+1)%n, dy=(j?ht(j,k):B+ht(0,k+1))-ht(i,k);
   assert(dy>=0,"literal monotone chart");rises+=(dy>0);steps++;
  }
  assert(rises*Q===m*(n*Q-score),"literal endpoint transition count");
 }
 boards++;
}
run([3,5,7,11],false,true);
run([3,5,7,11],true,false);
run([3,5,7,11,13],false,false);
run([3,5,7,11,13],true,false);
run([5,7,11,13],false,true);
run([5,7,11,13],true,false);
console.log(JSON.stringify({boards,profiles,steps}));
