
function scan(limit,stop){
 const F=new Uint8Array((limit>>>4)+1);const bad=n=>(F[n>>>4]>>(n>>1&7))&1;for(let p=3;p*p<=limit;p+=2)if(!bad(p))for(let j=p*p;j<=limit;j+=2*p)F[j>>>4]|=1<<(j>>1&7);
 let g=new Uint16Array(stop+1),prev=3,j=0,A=[],B=[],max=0,maxSpill=0,events=[],spills=[],wall=0,counts=[],sumWork=0;
 function parityAt(n,r){let x=0,k=r;for(;;){x^=g[n-k]&1;if(!k)break;k=(k-1)&r}return x}
 for(let p=5;p<=limit&&j<stop;p+=2){if(bad(p))continue;j++;g[j]=(p-prev)/2; prev=p;
 let v=g[j],last=v>1?0:-1,spill=0,spillEnter=0,ones=0,lenOld=A.length;B[0]=v;
 for(let i=1;i<j;i++){
  if(i>lenOld&&v<=1)break;
  let a;if(i<=lenOld)a=A[i-1];else{if(!spill)spillEnter=v;a=parityAt(j-1,i-1);spill++;ones+=a}
  v=Math.abs(v-a);B[i]=v;if(v>1)last=i;
 } B.length=last+1;sumWork+=B.length;let tmp=A;A=B;B=tmp;
 if(A.length===j)wall++;
 if(A.length>max){max=A.length;events.push({j,p,max,g:g[j],old:lenOld});}
 if(spill>maxSpill){maxSpill=spill;spills.push({j,p,spill,spillEnter,ones,g:g[j],old:lenOld});}
 if(j%1000000===0){let t={j,p,max,maxSpill,wall,totalWork:sumWork};counts.push(t);if(j%5000000===0)console.log(t);}
 }
 return {j,prev,max,maxSpill,wall,events,spills,counts,sumWork};
}
let out=scan(400000000,20000000);console.log(out);if(out.max!==238||out.maxSpill!==216||out.wall!==0)throw Error("record");
