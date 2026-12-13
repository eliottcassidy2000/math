'use strict';
const assert=(x,msg)=>{if(!x)throw Error(msg)};
function optimum(k){
 const used=new Set(['0,1']), scores=[1,-1];
 function solve(left){
  if(!left)return 0;
  let n=scores.length,best=-Infinity;
  for(let i=0;i<=n;i++)for(let j=i+1;j<=n+1;j++){
   if(j===n+1&&i!==n)continue;
   const e=i+','+j;if(used.has(e))continue;
   while(scores.length<=j)scores.push(0);
   let g=(scores[i]-scores[j])**2;
   used.add(e);
   scores[i]++;scores[j]--;const plus=solve(left-1);
   scores[i]-=2;scores[j]+=2;const minus=solve(left-1);
   scores[i]++;scores[j]--;scores.length=n;
   used.delete(e);best=Math.max(best,g+(plus+minus)/2);
  }
  return best;
 }
 return solve(k-1);
}
for(const [k,want] of [[2,1],[3,5],[4,10],[5,127/8]]){
 const got=optimum(k);assert(got===want,'Bellman value '+k);
 console.log('exact',k,got);
}
let seed=0x7dad1b31;
function next(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0}
for(let h=1;h<=12;h++){
 const f=x=>Math.max(0,Math.abs(x)-h)**2;
 for(let d=-100;d<=100;d++){
  const delta=(f(d-1)+f(d+1))/2-f(d);
  assert(delta===(Math.abs(d)>h?1:Math.abs(d)===h?.5:0),'threshold drift');
 }
 let trials=0;
 for(const [n,k] of [[64,60],[96,200],[128,700]])for(let j=0;j<12;j++){
  let D=Array(n).fill(0), maxima=Array(n).fill(0),used=new Set(),ever=new Set(),highTotal=0,highCount=0;
  let ss=0;
  for(let i=0;i<k;i++){
   let a,b,q=-1;
   for(let r=0;r<12;r++){
    const u=next()%n,v=next()%n;if(u===v||used.has(Math.min(u,v)*n+Math.max(u,v)))continue;
    if((D[u]-D[v])**2>q){[a,b]=[u,v];q=(D[u]-D[v])**2}
   }
   if(q<0){i--;continue}
   const P=D.reduce((s,x)=>s+f(x),0);
   if(Math.abs(D[a])>=h&&Math.abs(D[b])>=h){highTotal+=q;highCount++}
   else assert(q<=(Math.sqrt(P)+2*h)**2+1e-9,'ordinary gain');
   used.add(Math.min(a,b)*n+Math.max(a,b));
   const s=(next()&1)?1:-1,prev=i-ss/2;
   ss-=D[a]**2+D[b]**2;D[a]+=s;D[b]-=s;ss+=D[a]**2+D[b]**2;
   assert((i+1-ss/2-prev)**2===q,'posterior wedge gain');
   for(const v of [a,b]){
    maxima[v]=Math.max(maxima[v],Math.abs(D[v]));
    if(Math.abs(D[v])>=h)ever.add(v);
   }
  }
  assert(highCount<=ever.size*(ever.size-1)/2,'exception count');
  assert(ever.size*h<=2*k,'high vertices incidence');
  assert(highTotal<=2*ever.size*maxima.reduce((s,v)=>s+v*v,0),'exception energy');
  trials++;
 }
 console.log('threshold',h,'validated on',trials,'seeded walks');
}