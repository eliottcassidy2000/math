const rows=[];
for(const q of [3,7,11,19]){
 const all=(1<<q)-1,S=new Set();
 for(let i=1;i<q;i++)S.add(i*i%q);
 const prev=Array.from({length:q},(_,j)=>Array.from({length:q},(_,i)=>i).reduce((a,i)=>a|(S.has((j-i+q)%q)?1<<i:0),0));
 const F=new Float64Array((1<<q)*q);
 const bit=x=>31-Math.clz32(x);
 for(let A=1;A<=all;A++){
  for(let R=A;R;R&=R-1){
   const u=R&-R,j=bit(u),P=A^u;
   let h=+(P===0);
   for(let W=P&prev[j];W;W&=W-1)h+=F[P*q+bit(W&-W)];
   if(!Number.isSafeInteger(h))throw new Error('nonexact');
   F[A*q+j]=h;
  }
 }
 let H=0;for(let j=0;j<q;j++)H+=F[all*q+j];
 if(!Number.isSafeInteger(H))throw new Error('nonexact');
 const factors=[];let h=H;
 for(let p=2;p*p<=h;p++)if(h%p===0){
  let e=0;while(h%p===0){h/=p;e++}factors.push([p,e]);
 }
 if(h>1)factors.push([h,1]);
 rows.push({q,H,perEdge:2*H/q,factors});
}
console.log(JSON.stringify(rows,null,2));
