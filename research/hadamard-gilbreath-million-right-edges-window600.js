// Finite Gilbreath append certificate, 1,048,576 consecutive gaps from prime 3.
// Adapt the exact no-overload criterion from Fermat's last-overload note:
// https://github.com/eliottcassidy2000/math/blob/2bde3009d022b9a6c77089067b7e29c33a89973f/research/fermat-gilbreath-last-overload-exact-right-interval.md
//
// d_i is the right-edge driver at depth i in the half-gap array.
// Overload is d_i > 1+sum_{j>i} d_j, or P_i+2d_i>1+sum_j d_j,
// where P_i sums earlier drivers. All d_i<=1 pass automatically.
// If horizontal row H is binary, every deeper driver is binary.
// Thus check each row-H entry, bound the LHS below H, and bound the
// RHS from below with the first W entries. No unknown tail data is used.
// Any next gap at most that same lower bound enters the full aperture.
// If all counts below are zero, this certifies every smaller hypothetical
// next gap with the *true old prefix fixed*, not arbitrary prior changes.
function certificates(Q,H=200,W=600){
 const N=Math.ceil(2*(Q+10)*Math.log(Q+10)),s=new Uint8Array(N+1),p=[];
 for(let i=2;i*i<=N;i++)if(!s[i])for(let j=i*i;j<=N;j+=i)s[j]=1;
 for(let i=3;i<=N&&p.length<=Q;i+=2)if(!s[i])p.push(i);
 if(p.length!==Q+1)throw Error("sieve too short");
 let edge=new Int32Array(W),cap=1,over=0,cooling=0,beyond=0,wall=0,first=[],minMargin=Infinity, tight=null, records=[];
 for(let j=0;j<Q;j++){
  const x=(p[j+1]-p[j])/2, width=Math.min(j+1,W);let y=x,sum=0,peak=-1,at=-1;
  if(x>cap){beyond++;if(!first[0])first[0]=[j+1,p[j+1],x,cap];}
  for(let k=0;k<width;k++){
   let old=edge[k];edge[k]=y;
   if(k<H&&sum+2*y>peak&&y>1){peak=sum+2*y;at=k;}
   sum+=y;y=Math.abs(y-old);
  }
  cap=sum+1;
  if(j>=H&&edge[H]>1){cooling++;if(!first[1])first[1]=[j+1,p[j+1],edge[H]];}
  if(peak>cap){over++;if(!first[2])first[2]=[j+1,p[j+1],at,peak-cap];}
  if(j< W&&edge[j]>1)wall++;
  if(j>=W&&peak>=0&&cap-peak<minMargin){minMargin=cap-peak;tight=[j+1,p[j+1],at,edge[at]];}
  if(j+1===Q||j+1===65536||j+1===1048576)records.push([j+1,p[j+1],cooling,over,beyond,wall,minMargin,tight]);
 }
 return {records,first};
}
const answer=certificates(1048576);
console.log(JSON.stringify(answer,null,2));
if(answer.records.some(r=>r.slice(2,6).some(x=>x!==0))) throw Error("certificate condition failed");
