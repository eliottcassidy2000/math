// Replay the 151-entry side of the million-append certificate.
// Main question: holding each tested driver's exact upper value fixed,
// how much strictly LATER mass can be certified using parity alone?
// 38/1,048,576 edges need more than the parity payment. Hardy's path
// matching on the immediately preceding edge supplies sufficient lower
// bounds in 37 of the 38. On the one remaining edge, at prime 15,204,131,
// every parity deficit is at depth <=94 and is at most seven; knowing
// that depth 95 is even and >=8 pays all of them. Its actual value is 24.
//
// This tests suffix payments, rather than dropping magnitudes from the
// left prefix of the peak formula. It keeps the tested driver's magnitude
// (or a certified upper bound). The next-gap cap is separate: 8 rows
// need more than parity for that gate and are checked with exact mass.
// The finite prefix, including binary horizon 146, is checked directly.
// Hardy: https://github.com/eliottcassidy2000/math/blob/9403cc330b8748bfc61eda9b7c56f5a9eea0f987/research/hardy-gilbreath-parity-matching-seam.md
function certificates(Q,H=200,W=600){
 const N=Math.ceil(2*(Q+10)*Math.log(Q+10)),s=new Uint8Array(N+1),p=[];
 for(let i=2;i*i<=N;i++)if(!s[i])for(let j=i*i;j<=N;j+=i)s[j]=1;
 for(let i=3;i<=N&&p.length<=Q;i+=2)if(!s[i])p.push(i);
 if(p.length!==Q+1)throw Error("sieve too short");
 let edge=new Int32Array(W),cap=1,over=0,cooling=0,beyond=0,wall=0,first=[],minMargin=Infinity, tight=null, records=[],miss=0,firstMiss=null,minParitySlack=1000000,worst=null,misses=[],capMiss=0,capFirst=null;
 for(let j=0;j<Q;j++){
  const x=(p[j+1]-p[j])/2, width=Math.min(j+1,W);let y=x,sum=0,peak=-1,at=-1,ones=0,parPeak=-1,iPar=-1;
  if(x>cap){beyond++;if(!first[0])first[0]=[j+1,p[j+1],x,cap];}
  for(let k=0;k<width;k++){
   let old=edge[k];edge[k]=y;
   if(k<H&&sum+2*y>peak&&y>1){peak=sum+2*y;at=k;}
   sum+=y;ones+=y&1;
   if(k<H&&y>1&&ones+y>parPeak){parPeak=ones+y;iPar=k;}
   y=Math.abs(y-old);
  }
  cap=sum+1;
  const nx=p[j+2]===undefined?0:(p[j+2]-p[j+1])/2;
 if(nx>ones+1){capMiss++;if(!capFirst)capFirst=[j+1,p[j+1],nx,ones];}
 if(parPeak>ones+1){miss++;
 const old=[];for(let h=Math.max(0,j-W+1);h<j;h++){
   let r=(p[h+1]-p[h])/2;for(let k=0;k<old.length;k++){let q=old[k];old[k]=r;r=Math.abs(r-q);}old.push(r);
 }
 let ps=0,B=0,C=0,mw=0,qmin=1000,smin=1000,fail=0;
 for(let i=width-1;i>=0;i--){
   if(edge[i]>1){let slack=1+ps+2*B-edge[i];qmin=Math.min(qmin,slack);smin=Math.min(smin,1+ps+2*mw-edge[i]);if(slack<0)fail++;}
   ps+=edge[i]&1;
   if(i+1<width){let w=Math.max(0,(old[i]-(edge[i]&1)-(edge[i+1]&1))/2),z=Math.max(B,C+w);C=B;B=z;mw=Math.max(mw,w);}
 }
 misses.push([j+1,p[j+1],fail,qmin,smin]);if(!firstMiss)firstMiss=[j+1,p[j+1],iPar,parPeak,ones];}
  if(j>500&&parPeak>=0&&ones+1-parPeak<minParitySlack){minParitySlack=ones+1-parPeak;worst=[j+1,p[j+1],iPar,parPeak,ones];}
  if(j>=H&&edge[H]>1){cooling++;if(!first[1])first[1]=[j+1,p[j+1],edge[H]];}
  if(peak>cap){over++;if(!first[2])first[2]=[j+1,p[j+1],at,peak-cap];}
  if(j< W&&edge[j]>1)wall++;
  if(j>=W&&peak>=0&&cap-peak<minMargin){minMargin=cap-peak;tight=[j+1,p[j+1],at,edge[at]];}
  if(j+1===Q||j+1===65536||j+1===1048576)records.push([j+1,p[j+1],cooling,over,beyond,wall,minMargin,tight]);
 }
 return {records,first,miss,firstMiss,minParitySlack,worst,misses,capMiss,capFirst};
}
const answer=certificates(1048576,146,151);
const fails=answer.misses.filter(x=>x[2]>0);
console.log(JSON.stringify({records:answer.records, parityMiss:answer.miss, capParityMiss:answer.capMiss, fails},null,2));
if(answer.records.some(r=>r.slice(2,6).some(x=>x!==0)) ||
   answer.miss!==38 || answer.capMiss!==8 ||
   JSON.stringify(fails)!==JSON.stringify([[983014,15204131,7,-2,-3]]))
 throw Error("finite certificate mismatch");
function local(P,W=151){
const L=P-10000,N=P+500,s=new Uint8Array(N-L+1);for(let i=2;i*i<=N;i++)for(let j=Math.max(i*i,Math.ceil(L/i)*i);j<=N;j+=i)s[j-L]=1;
const p=[];for(let i=L;i<=N;i++)if(!s[i-L])p.push(i);
const t=p.indexOf(P);if(t<W)throw Error("small sample");
const a=p.slice(t-W,t+1).slice(1).map((x,j)=>(x-p[t-W+j])/2);
function edge(a){let e=[];for(let y of a){for(let k=0;k<e.length;k++){let d=e[k];e[k]=y;y=Math.abs(y-d);}e.push(y)}return e;}
return {a,d:edge(a.slice(0,-1)),e:edge(a),nx:(p[t+1]-P)/2};
}
function bound(d,b,i,contract){
 const B=b.slice(i);if(B.length===0)return 0;
 const runs=[1],par=[B[0]],w=[];
 for(let j=i;j<d.length;j++){if(!d[j]&&contract)runs[runs.length-1]++;else{runs.push(1);par.push(b[j+1]);w.push(Math.max(0,(d[j]-b[j]-b[j+1])/2));}}
 const M=Math.max(0,...w);let v=Array.from({length:M+1},(_,x)=>x*runs[0]);
 for(let j=1;j<runs.length;j++){let S=v.slice();for(let x=M-1;x>=0;x--)S[x]=Math.min(S[x],S[x+1]);v=S.map((_,x)=>x*runs[j]+S[Math.max(0,w[j-1]-x)]);}
 return B.reduce((x,y)=>x+y,0)+2*Math.min(...v);
}
const e=local(15204131).e;
if(e[95]!==24)throw Error("threshold witness mismatch");
for(let i=0;i<e.length;i++){
 const deficit=e[i]-1-e.slice(i+1).reduce((s,x)=>s+(x&1),0);
 if(deficit>0&&(i>=95||deficit>7))throw Error("threshold doesn't cover deficit");
}
