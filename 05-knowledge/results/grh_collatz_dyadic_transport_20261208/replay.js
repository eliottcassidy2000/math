const mod=(x,q)=>(x%q+q)%q;
const half=(x,q)=>mod(mod(x,q)*(q+1)/2,q);
const ok=(t,s)=>{if(!t)throw Error(s);};
function cycles(q){
 const gone=new Set(), lengths=[];
 for(let x=0;x<q;x++)if(!gone.has(x)){
  let a=x,l=0;do{gone.add(a);a=mod(3*a,q);l++;}while(x!==a);
  lengths.push(l);
 }
 return lengths.sort((a,b)=>a-b);
}
for(const q of [7,19,37,63+2,77,101]){
 if(q%3===0)continue;
 const L=Math.ceil(Math.log2(q))+1;
 for(let k=1;k<q;k++){
  let r=k,s=0;for(let j=0;j<L;j++){s+=4*Math.sin(Math.PI*r/q)**2;r=half(r,q);}
  ok(s>=2-1e-10,'dyadic spectral coverage');
 }
 for(const e of [-1,1])for(let m=1;m<=7;m++){
  const words=new Set();
  for(let a=0;a<2**m;a++){
   let n=a,w=0,odds=0;for(let j=0;j<m;j++){const odd=mod(n,2);w|=odd<<j;odds+=odd;n=odd?(3*n+e)/2:n/2;}
   words.add(w);
   let b=a+2**m*q;for(let j=0;j<m;j++)b=mod(b,2)?(3*b+e)/2:b/2;
   ok(b-n===q*3**odds,'wrong affine lift');
  }
  ok(words.size===2**m,'not a parity chart');
 }
 const cs=cycles(q),ker=cs.filter(x=>x%2===0).length;
 console.log({q,cs,ker});
}
