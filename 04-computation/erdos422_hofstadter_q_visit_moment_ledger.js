
const N=2**23, U=2**21, Q=new Int32Array(N+1), first=new Uint32Array(U+1),last=new Uint32Array(U+1), counts=new Uint16Array(U+1);
Q[1]=Q[2]=first[1]=1;last[1]=2;counts[1]=2;
let max=1,skipHits=0,late=0, minLate=Infinity;const checkpoints=[2**21,3*2**20,2**22,5*2**20,3*2**21,2**23];
const stats=checkpoints.map(T=>({T,minLater:Infinity}));
for(let n=3;n<=N;n++){
 const a=n-Q[n-1],b=n-Q[n-2];if(a<1||b<1||a>=n||b>=n)throw Error(n);
 const v=Q[n]=Q[a]+Q[b];if(n>2**22)minLate=Math.min(minLate,v);
 if(v<=U){if(!first[v]){first[v]=n;skipHits+=+(v<=max);late+=+(n>2**22);}last[v]=n;if(++counts[v]===0)throw Error('overflow');}
 max=Math.max(max,v);
 for(const r of stats)if(n>r.T)r.minLater=Math.min(r.minLater,v);
}
const out=[];
for(let k=16;k<=20;k++){
 const lo=2**k,hi=2*lo,sz=hi-lo,hist=Array(15).fill(0),record=[0,0,0,0],times=[0,0,0,0],outside=[0,0,0,0];
 let z=0,s=0, surplus=0,mostLate=[0,0,0], def=0,f0=0,f1=0,f2=0,f3=0,f4=0,f5=0;
 for(let v=lo;v<hi;v++){
  const h=counts[v];hist[Math.min(h,14)]++;s+=h;surplus+=Math.max(0,h-2);def+=+(h===1);
  if(!h)z++;else{
   for(let i=0;i<4;i++){const d=2**(2+i);times[i]+=+(Math.abs(first[v]-2*v)*d>v);outside[i]+=+(Math.abs(last[v]-2*v)*d>v);}
   if(Math.abs(first[v]-2*v)/v>mostLate[0])mostLate=[Math.abs(first[v]-2*v)/v,v,first[v]];
  }
  f0++;f1+=h;f2+=h*(h-1)/2;f3+=h*(h-1)*(h-2)/6;f4+=h*(h-1)*(h-2)*(h-3)/24;f5+=h*(h-1)*(h-2)*(h-3)*(h-4)/120;
 }
 if(2*z!==2*sz-s+surplus-def)throw Error('ledger');
 const mom=[f0,f1,f2,f3,f4,f5].map((x,i)=>x/sz);
 out.push({lo,hi,hist,s,z,surplus,def,times,outside,mostLate,mom,order3:mom[0]-mom[1]+mom[2]-mom[3],order5:mom[0]-mom[1]+mom[2]-mom[3]+mom[4]-mom[5], certificate:(15*f0-15*f1+15*f2-15*f3+14*f4-10*f5)/(15*sz)});
}
if(max!==4500733||late!==6351||out.at(-1).z!==141826||out.at(-1).s!==2097209)throw Error('changed replay');
console.log(JSON.stringify({N,U,max,minLate,late,skipHits,stats,out}));