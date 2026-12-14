function cert(N=5000000,M=90000000){
 const s = new Uint8Array(M+1), p=new Uint32Array(N+1);let z=0;
 for(let a=2;a<=M&&z<=N;a++)if(!s[a]){if(a>=3)p[z++]=a;if(a*a<=M)for(let b=a*a;b<=M;b+=a)s[b]=1;}
 if(z!==N+1)throw Error("sieve limit");
 const row=new Uint16Array(N);
 for(let i=0;i<N;i++)row[i]=(p[i+1]-p[i])/2;
 const trail=[];let finish=-1,earlyBad=[];
 for(let t=0;t<N;t++){
  let count=0, max=0, left=0, right=0;
  for(let i=0;i<N-t;i++){const x=row[i];if(x>1){count++;if(count===1)left=i;right=i;}if(x>max)max=x;}
  if(t%16===0||count<=20)trail.push({t,count,max,left,right});
  if(row[0]>1)earlyBad.push(t);
  if(!count){finish=t;break;}
  if(t>=499)break;
  for(let i=0;i<N-t-1;i++)row[i]=Math.abs(row[i+1]-row[i]);
 }
 return {N,lastPrime:p[N],trail,finish,earlyBad};
}
const result=cert();
if(result.finish!==161||result.lastPrime!==86028221||result.earlyBad.length||result.trail.at(-2).count!==3)throw Error("certificate mismatch");
console.log(result);