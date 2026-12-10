const gcd=(x,y)=>y?gcd(y,x%y):x;
function hist(q,B,t){
 const H=Math.sqrt(q/B)/t,s=new Set(),bins=[0,0,0,0],tail=[0,0,0,0];let count=0;
 for(let b=2;b<=H;b++)for(let a=1;a<b;a++)if(gcd(a,b)===1){
   let lo=Math.ceil((q*a-B*b)/b),hi=Math.floor((q*a+B*b)/b);
   for(let r=lo;r<=hi;r++)if(B<r&&r<q-B){
     if(s.has(r))throw Error("overlapping cone rays");s.add(r);
     const d=b*r-q*a,e=Math.abs(d),D=B*b+e;
     let l=Math.ceil(q/D);
     while((a*l+Math.sign(d))%b!==0)l++;
     const k=(q-e*l)/b;if(!Number.isInteger(k)||k<0)throw Error("incorrect phase");
     const C=k+e,W=e*k;if(C<t*Math.sqrt(B*q))continue;
     count++;const j=Math.min(3,Math.floor(8*W/(B*q)));bins[j]++;
     if(C>=2*t*Math.sqrt(B*q))tail[j]++;
   }
 }
 return {q,B,t,count,scaled:t*t*count/(q-1),bulk:bins.map(x=>x/count),tail:tail.map(x=>x/count)};
}
for(const q of [100003,1000003,10000019])for(const B of [1,3])console.log(hist(q,B,5));
