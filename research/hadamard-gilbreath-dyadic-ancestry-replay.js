let count=0, oddChecks=0;
for(let n=1;n<=8;n++) for(let w=0;w<4**n;w++){
 const top=Array.from({length:n},(_,j)=>(w>>(2*j))&3), a=[top];for(let s=1;s<n;s++)a.push(a[s-1].slice(0,-1).map((v,i)=>Math.abs(v-a[s-1][i+1])));
 const p=[top.map(x=>x&1)];for(let s=1;s<n;s++)p.push(p[s-1].slice(0,-1).map((v,i)=>v^p[s-1][i+1]));
 const memo=new Map;
 function b(s,i){
  const key=s*n+i;if(memo.has(key))return memo.get(key);
  if(!s)return top[i]>>1;
  let z=0;
  if(p[s][i]){
   const u=i+(p[s-1][i]^1),v=2*i+1-u;
   z=b(s-1,u)&(b(s-1,v)^1);
  }else{
   let r=s-1;
   while(r>0&&!p[r][i])r--;
   const L=s-r;
   for(let j=0;j<=L;j++)if((j&L)===j)z^=b(r,i+j);
  }
  memo.set(key,z);return z;
 }
 for(let s=0;s<n;s++)for(let i=0;i<n-s;i++){
  if((2*b(s,i)+p[s][i])!==a[s][i])throw Error([n,w,s,i]);count++;
 }
}
for(let n=1;n<=15;n++){
 let counts=Array(n).fill(0);
 for(let w=0;w<2**n;w++){
  const p=[Array.from({length:n},(_,j)=>(w>>j)&1)];
  for(let s=1;s<n;s++)p.push(p[s-1].slice(0,-1).map((v,i)=>v^p[s-1][i+1]));
  if(p[n-1][0]){let i=0;for(let s=n-2;s>=0;s--)i+=p[s][i]^1;counts[i]++;oddChecks++;}
 }
 let c=1;for(let i=0;i<n;i++){if(counts[i]!==c)throw Error("binomial");c=c*(n-1-i)/(i+1);}
}
console.log({count,oddChecks});
