// Compare finite-depth merges and Newton lifetimes with raw absolute differences.
let words=0,cuts=0;
for(const M of [2,3,4,5]){
 const nmax=M===2?8:M===3?7:M===4?6:5;
 for(let n=1;n<=nmax;n++)for(let k=0;k<(M+1)**n;k++){
  let z=k;const a=Array.from({length:n},()=>{const q=z%(M+1);z=Math.floor(z/(M+1));return q;});
  const hits=[],first=Array(n-1).fill(Infinity);
  let row=a.slice();
  for(let t=0;t<n;t++){
   row.forEach((h,x)=>{
    const anc=a.slice(x,x+t+1);let q=0;if(anc.every(y=>y===0||y===M)){for(let j=0;j<=t;j++)if((j&t)===j)q^=anc[j]/M;}
    if((h===M)!==!!q)throw Error("maximum support"); const m=anc.filter(v=>v>0&&v<M); if(m.length&&h>M-Math.min(...m.map(v=>Math.min(v,M-v))))throw Error("high band");
    if(h===M){hits.push({x,t});for(let c=x;c<x+t;c++)first[c]=Math.min(first[c],t);}
   });
   row=row.slice(1).map((v,i)=>Math.abs(v-row[i]));
  }
  let high=-1;const want=Array(n-1).fill(Infinity);
  for(let L=0;L<n;){
   if(a[L]!==0&&a[L]!==M){L++;continue;}
   let R=L;while(R+1<n&&(a[R+1]===0||a[R+1]===M))R++;
   const set=[];for(let j=L;j<R;j++)if(a[j]!==a[j+1])set.push(j);
   for(let c=L;c<R;c++)for(const j of set)want[c]=Math.min(want[c],Math.abs(c-j)+1);
   for(let i=0;i<=R-L;i++){
    let q=0;for(let j=0;j<=i;j++)if((j&i)===j)q^=a[L+j]/M;
    if(q)high=Math.max(high,i);
   }L=R+1;
  }
  if(first.some((x,i)=>x!==want[i]))throw Error("earliest cut");
  if(high!==hits.reduce((s,h)=>Math.max(s,h.t),-1))throw Error("lifetime");
  words++;cuts+=n-1;
 }
}
console.log({words,cuts});