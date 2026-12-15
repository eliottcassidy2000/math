function two(q){
 const mod=(x)=>(x%q+q)%q;
 const inv=Array(q).fill(0);inv[1]=1;
 for(let i=2;i<q;i++)inv[i]=mod(-Math.floor(q/i)*inv[q%i]);
 let best=null;
 const first=new Int32Array(q),last=new Int32Array(q),base=new Int32Array(q),step=new Int32Array(q);
 for(let ell=1;ell<=((q-1)>>1);ell++){
  const a=ell-1,jstar=ell*inv[2]%q;
  for(let j=0;j<q;j++){
   base[j]=mod(j*(j-1)*inv[2]-2*Math.max(0,j-1-a));
   step[j]=inv[mod(2*ell-4*j)];
  }
  for(let x=0;x<q;x++){
   if(mod(x+base[jstar])===0)continue;
   first.fill(-1);
   for(let j=0;j<q;j++)if(j!==jstar){
    const k=mod(-(x+base[j])*step[j]);
    if(first[k]<0)first[k]=j;
    last[k]=j;
   }
   let f=-1,p=-1;
   for(let k=0;k<=q;k++){
    if(k===q){const len=f+q*q-p-1;if(!best||len>best.len)best={q,len,ell,x,start:p+1};break;}
    if(first[k]<0)continue;
    if(f<0)f=k*q+first[k];
    else {const len=k*q+first[k]-p-1;if(!best||len>best.len)best={q,len,ell,x,start:p+1};}
    p=k*q+last[k];
   }
  }
 }
 let r=best.x,v=0,end=best.start+best.len;
 for(let j=0;j<=end;j++){
  if(j===best.start-1||j===end){if(r!==0)throw Error("bad boundary "+JSON.stringify(best));}
  if(j>=best.start&&j<end&&r===0)throw Error(JSON.stringify(best));
  r=mod(r+v);v=mod(v+((j%q===best.ell-1||j%q===q-1)?-1:1));
 }
 return best;
}
function brute(q){
 let best=0;
 for(let a=0;a<q;a++)for(let b=a+1;b<q;b++)for(let x=0;x<q;x++)for(let v0=0;v0<q;v0++){
  let r=x,v=v0,l=0;
  for(let j=0;j<2*q*q;j++){
   l=r===0?0:l+1;best=Math.max(best,l);
   r=(r+v)%q;v=(v+q+((j%q===a||j%q===b)?-1:1))%q;
  }
 }
 return best;
}
for(const q of [5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,101,127,251,509]){
 const z=two(q);
 if(q<=11&&brute(q)!==z.len)throw Error(JSON.stringify(z));
 console.log(z);
}