function make(g,r,t,d){
 if(!t) return d===0?[]:null;
 const k=Math.ceil(d/g);
 if(d>r||k>t||k>d-t||2*k>d)return null;
 let sizes=Array(k).fill(2), extra=d-2*k;
 for(let i=0;i<k;i++){let a=Math.min(g-2,extra);sizes[i]+=a;extra-=a;}
 let counts=Array(k).fill(1),left=t-k;
 for(let i=0;i<k;i++){const a=Math.min(sizes[i]-2,left);counts[i]+=a;left-=a;}
 if(extra||left)throw Error("unallocated");
 return sizes.map((n,i)=>[n,counts[i]]);
}
function run(){
 let shapes=0;for(let g=2;g<=20;g++)for(let r=1;r<=150;r++)for(let t=0;t<r;t++){
  let lo=Math.ceil(g*t/(g-1)),hi=Math.min(g*t,r);
  for(let d=lo;d<=hi;d++){const z=make(g,r,t,d);if(!z||z.reduce((s,x)=>s+x[0],0)!==d||z.reduce((s,x)=>s+x[1],0)!==t)throw Error([g,r,t,d]);shapes++;}
 }
 let blocks=0;
 for(let [g,F] of [[2,7],[3,11],[4,19],[5,37],[6,67]]){
  const q=1<<g;
  const mul=(a,b)=>{let c=0;for(;b;b>>=1){if(b&1)c^=a;a<<=1;if(a&q)a^=F;}return c;};
  const pack=(a)=>a.reduce((s,x,i)=>s^(BigInt(x)<<BigInt(g*i)),0n);
  function rank(A){const M={};let u=0;for(let a of A)while(a){const j=a.toString(2).length;if(M[j])a^=M[j];else{M[j]=a;u++;break;}}return u;}
  for(let n=2;n<=g;n++)for(let t=1;t<n;t++){
   let a=Array.from({length:n},(_,i)=>1<<i), domain=[], defect=[], expansion=[];
   for(let j=0;j<t;j++){
    for(let i=0;i<g;i++){
      const b=a.map(x=>mul(x,1<<i));
      domain.push(pack(b));defect.push(pack(b.map(x=>mul(x,x)^x)));
      expansion.push(pack(a.map(x=>(x>>i)&1)));
    }
    a=a.map(x=>mul(x,x));
   }
   if(rank(domain)!==g*t||rank(defect)!==g*t||rank(expansion)!==n)throw Error([g,n,t]);
   blocks++;
  }
 }
 return {shapes,blocks};
}
console.log(run());
