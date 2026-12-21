// Uses the same consecutive-prime panel and no-overload theorem as
// https://github.com/eliottcassidy2000/math/blob/a62ddc38acc4acd09c5d3ffc449cf4c6b9c2e82d/research/hadamard-gilbreath-million-right-edges-window600.js
//
// For a given edge let B=max(max_{i<H,d_i>1}(prefix_i+2*d_i)-1,
//                            nextHalfGap-1).
// The least first-segment length whose exact mass pays both tests is
// the first crossing of B. H=161 is independently certified binary
// over the entire panel in the same sweep. Values >H need not be read
// for the maximum, and values after the crossing need not be read for
// payment. 151 is sharp only for this particular first-segment
// certificate; it is not a lower bound on other verification schemes.
function certificates(Q,H=200,W=600){
 const N=Math.ceil(2*(Q+10)*Math.log(Q+10)),s=new Uint8Array(N+1),p=[];
 for(let i=2;i*i<=N;i++)if(!s[i])for(let j=i*i;j<=N;j+=i)s[j]=1;
 for(let i=3;i<=N&&p.length<=Q;i+=2)if(!s[i])p.push(i);
 if(p.length!==Q+1)throw Error("sieve too short");
 let edge=new Int32Array(W),cap=1,over=0,cooling=0,beyond=0,wall=0,first=[],minMargin=Infinity, tight=null, records=[],maxNeeded=0,witness=null;
 for(let j=0;j<Q;j++){
  const x=(p[j+1]-p[j])/2, width=Math.min(j+1,W);let y=x,sum=0,peak=-1,at=-1;
  if(x>cap){beyond++;if(!first[0])first[0]=[j+1,p[j+1],x,cap];}
  for(let k=0;k<width;k++){
   let old=edge[k];edge[k]=y;
   if(k<H&&sum+2*y>peak&&y>1){peak=sum+2*y;at=k;}
   sum+=y;y=Math.abs(y-old);
  }
  cap=sum+1;
  const budget=Math.max(peak-1,(p[j+2]===undefined?0:(p[j+2]-p[j+1])/2)-1); let b=budget, d=0;
  for(;d<width&&b>0;d++)b-=edge[d];
  if(b>0)d=width+1;
  if(d>maxNeeded){maxNeeded=d;witness=[j+1,p[j+1],at,peak,budget];}
  if(j>=H&&edge[H]>1){cooling++;if(!first[1])first[1]=[j+1,p[j+1],edge[H]];}
  if(peak>cap){over++;if(!first[2])first[2]=[j+1,p[j+1],at,peak-cap];}
  if(j< W&&edge[j]>1)wall++;
  if(j>=W&&peak>=0&&cap-peak<minMargin){minMargin=cap-peak;tight=[j+1,p[j+1],at,edge[at]];}
  if(j+1===Q||j+1===65536||j+1===1048576)records.push([j+1,p[j+1],cooling,over,beyond,wall,minMargin,tight]);
 }
 return {records,first,maxNeeded,witness};
}
const answer=certificates(1048576,161,220);
console.log(JSON.stringify(answer,null,2));
if(answer.records.some(r=>r.slice(2,6).some(v=>v!==0)) ||
   answer.maxNeeded!==151 || answer.witness[0]!==733725)
  throw Error("certificate condition failed");
