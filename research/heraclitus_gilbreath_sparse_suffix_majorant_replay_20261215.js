// Node.js, no external packages. Usage: node <this-file> [sieve-limit]
const N=Number(process.argv[2]??10_000_000), mark=new Uint8Array(N+1), P=[];
for(let p=2;p*p<=N;p++) if(!mark[p]) for(let j=p*p;j<=N;j+=p) mark[j]=1;
for(let p=2;p<=N;p++) if(!mark[p]) P.push(p);
const R=[], base=32;
let H=base, gaps=0, stored=0, bits=0, full=0, peak=[0], lastExcess=[0], hot=[0], maxExtra=[0];
for(let i=2;i<P.length;i++){
 const g=(P[i]-P[i-1])/2, oldH=H, oldInterior=i-2;
 let x=g, mid=1, Q=0, S=0, d=1, newH=base, qLast=0, midLast=0, extra=0;
 function retain(){
   R[d]=x;
   if(x>1){newH=Math.max(newH,d); if(d>hot[0])hot=[d,P[i],x];}
 }
 function advance(a){
   S+=a; x=Math.abs(x-a); mid=Math.abs(mid-2*a); Q=Math.max(0,Q-a,a-1);
   if(Q)qLast=d; if(mid!==1)midLast=d;
 }
 for(;d<=oldH&&d<=oldInterior;d++){
   const a=R[d]; retain(); advance(a); stored++;
 }
 for(;d<=oldInterior;d++){
   if(x<=1&&Q===0&&mid===1)break;
   let a=0;
   for(let j=d;;j=(j-1)&d){a^=(P[i-1-j]>>1)&1; if(!j)break;}
   retain(); advance(a); extra++; bits++;
 }
 if(d>oldInterior){retain();full++;}
 if(Q||x>1||mid!==1||S+1<g)throw Error(JSON.stringify({p:P[i-1],next:P[i],d,Q,x,mid,S,g}));
 if(d-1>peak[0])peak=[d-1,P[i-1],P[i],g,qLast,midLast,oldH,extra,S];
 if(qLast>lastExcess[0])lastExcess=[qLast,P[i-1],P[i],g,midLast,oldH,extra,S];
 if(extra>maxExtra[0])maxExtra=[extra,P[i-1],P[i],g,qLast,midLast,oldH];
 H=newH; gaps++;
}
console.log(JSON.stringify({limit:N,primeCount:P.length,lastPrime:P.at(-1),gaps,stored,bits,full,peak,lastExcess,maxExtra,hot},null,2));
