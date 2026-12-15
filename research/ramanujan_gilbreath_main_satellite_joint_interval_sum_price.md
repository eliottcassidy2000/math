# The main and satellite collar tests do not compress to four raw sums

Combine the actual [55-window main collar](https://github.com/eliottcassidy2000/math/blob/6dcb7ac51191764a2042f1d86fd9ffa57ca5b9ef/research/gilbreath-248-gap-moving-cut-exact-two-counts.md) with the [depth-174/175 satellite panel](https://github.com/eliottcassidy2000/math/blob/fa65f16d1df4bf136031961664005eec48dce165/research/gilbreath_248_satellite_collar_exact_two_depth_read.md). Both use ending-rank offsets from the 248-gap anchor at 191,913,031 and depth 172. Use their independent synthetic 0/4 alternatives and pin the intervening gap between the panels. A raw contiguous interval sum can cross between panels.

The complete output (all main cap-four flags and the two satellite panel verdicts) takes **exactly five adaptive raw interval sums**, even allowing such crossings. With all nuisance marks pinned and only the six decisive heights free, the exact price drops to **four**. Just the one nuisance site +46, invisible to all the requested output, is enough to restore the five-read obstruction. In contrast, if the main output is only the original width-19 breach and not all 55 flags, the exact joint price is **four** even with the full nuisance family.

The respective upper bounds for the full chart are 3+2 and 2+2 by the named separate-panel banks. For the lower bound, pin all other nuisance variables and use only the marks +44,+46,+48,+50,+95,+98,+108. A contiguous raw sum, after subtracting known heights and dividing by four, is any contiguous sum of this ordered seven-bit register. The first panel's values reduce to the classes (0,1,2,2,1,2,1,2) indexed by its three flip bits; the second reports (x95·x98·x108,x108) in upper-height indicators. The exact recursion tests every first interval, recursing on every possible integer answer. It checks 128 completions, not all unrelated sites in the original strip. A lower bound on this restriction is valid on the full chart.

This is a local read-cost statement with supplied caps and synthetic alternatives. It does not establish that the frozen midsection or the entire prime wall enters the cap.

## Node.js replay

~~~js
function optimum(extra,deep){
 const J=[44,...(extra?[46]:[]),48,50,95,98,108],n=J.length,N=1<<n;
 const report=Array.from({length:N},(_,m)=>{
  const x=i=>m>>J.indexOf(i)&1;
  const j=x(44)+2*(1-x(48))+4*(1-x(50));
  const main=(deep?[1,0,0,0,0,0,0,0]:[0,1,2,2,1,2,1,2])[j];
  return main+4*x(108)+8*(x(95)&x(98)&x(108));
 });
 const queries=[];
 for(let i=0;i<n;i++)for(let j=i;j<n;j++){
  queries.push(Array.from({length:N},(_,m)=>{
   let z=0;for(let k=i;k<=j;k++)z+=m>>k&1;return z;
  }));
 }
 const mem=new Map;
 function go(S,d){
  if(S.every(i=>report[i]===report[S[0]]))return true;
  if(!d)return false;
  const key=d+':'+S.join(',');
  if(mem.has(key))return mem.get(key);
  for(const A of queries){
   const B=new Map;
   for(const m of S){if(!B.has(A[m]))B.set(A[m],[]);B.get(A[m]).push(m);}
   if(B.size>1&&[...B.values()].every(T=>go(T,d-1))){
    mem.set(key,true);return true;
   }
  }
  mem.set(key,false);return false;
 }
 const all=Array.from({length:N},(_,i)=>i);
 for(let d=0;d<=6;d++)if(go(all,d))return d;
}
if([optimum(false,false),optimum(true,false),optimum(true,true)].join()!=='4,5,4')throw Error('prices');
~~~
