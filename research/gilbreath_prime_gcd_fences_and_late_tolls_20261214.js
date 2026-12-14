let seed=173;const rnd=m=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>12)%m;};
let suffixes=0,locks=0;
for(let trial=0;trial<5000;trial++){
 const n=3+rnd(28),top=Array.from({length:n},()=>1+rnd(15)),R=[top];
 while(R.at(-1).length>1){let a=R.at(-1);R.push(a.slice(1).map((x,i)=>Math.abs(x-a[i])));}
 for(let t=0;t<n;t++)for(let i=0;i<R[t].length;i++){
  const h=R[t][i];if(h<2)continue;
  let j=i,r=t;
  while(r&&R[r-1][j]!==R[r-1][j+1]&&Math.min(R[r-1][j],R[r-1][j+1])===0){
   if(R[r-1][j+1]>R[r-1][j])j++;
   r--;
  }
  for(let k=i;k<=i+t-r;k++)if(R[r][k]%h)throw Error("gcd fence");
  suffixes++;
  if(r===1){const c=Math.min(top[j],top[j+1]);for(let k=i;k<=i+t;k++)if((top[k]-c)%h)throw Error("single payment");locks++;}
 }
}
console.log({suffixes,locks});
