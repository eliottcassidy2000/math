function apex(w){while(w.length>1)w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));return w[0];}
function choose(n,k){let z=1n;for(let t=1;t<=k;t++)z=z*BigInt(n+1-t)/BigInt(t);return z;}
const S=14,caps=[0,1,2,4,8,13];let checks=0,words=0;
for(let d=1;d<=7;d++)for(let mask=0;mask<2**d;mask++){
 let j=0;for(let z=mask;z;z&=z-1)j++;
 const counts=caps.map(()=>0);
 function gen(w,left){
  if(w.length===d+1){words++;let a=j,b=j,C=0;for(let t=0;t<d;t++){
   if((mask>>t)&1){a--;C+=apex(w.slice(a,b));}else{b++;C+=apex(w.slice(a+1,b+1));}
  }for(let q=0;q<caps.length;q++)if(C<=caps[q])counts[q]++;return;}
  for(let x=1;x<=left-d+w.length;x++)gen(w.concat(x),left-x);
 }
 gen([],S);
 for(let i=0;i<caps.length;i++){
  const bound=BigInt(S)*(1n<<BigInt(d*(d-1)/2))*choose(caps[i]+d,d);
  if(BigInt(counts[i])>bound)throw Error([d,mask,i]);
  checks++;
 }
}
console.log({checks,words});
