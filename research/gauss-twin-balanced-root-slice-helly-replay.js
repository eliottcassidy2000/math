// node research/gauss-twin-balanced-root-slice-helly-replay.js
const pop=x=>{let t=0;while(x){x&=x-1;t++}return t};
let N=0, vals=[];
for(let k=1;k<=4;k++){
 const S=1<<k, all=(1<<S)-1, levels=[];
 for(let r=0;r<=k;r++){
  const ok=new Uint8Array(all+1);ok[0]=1;let h=0;
  for(let F=1;F<=all;F++){
   N++;let A=S-1,O=0,rows=[];
   for(let bits=F;bits;bits&=bits-1){let i=31-Math.clz32(bits&-bits);A&=i;O|=i;rows.push(i)}
   const C=A^O, w=pop(rows[0]&C);ok[F]=rows.every(i=>pop(i&C)===w)&&w<=r&&r<=w+k-pop(C);
   if(!ok[F]&&rows.every(i=>ok[F^(1<<i)]))h=Math.max(h,rows.length);
  }
  levels.push(h);
 }
 vals.push(levels)
}
if(N!==328746||JSON.stringify(vals)!=='[[2,2],[2,2,2],[2,3,3,2],[2,3,4,3,2]]')throw Error('mismatch');
console.log({N,vals});
