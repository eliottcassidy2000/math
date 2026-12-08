function count(w) {
  const n=w.length+1, M=1<<n, V=M-1, adj=Array(n).fill(0);
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
    if(i!==0 || w[j-1]==='A') adj[i]|=1<<j; else adj[j]|=1;
  }
  const end=new Float64Array(M*n), h=new Float64Array(M);h[0]=1;
  for(let i=0;i<n;i++) end[(1<<i)*n+i]=1;
  for(let s=1;s<M;s++)for(let i=0;i<n;i++){
    const v=end[s*n+i]; if(!v)continue; h[s]+=v;
    for(let f=adj[i]&~s;f;f&=f-1){
      const b=f&-f, j=31-Math.clz32(b);end[(s|b)*n+j]+=v;
    }
  }
  let p2=0;for(let s=0;s<M;s++)p2+=h[s]*h[V^s];return [h[V],p2];
}
const pairs=[
  ['ABAAAAABBBABABB','ABAAAAAABBABABB',[[20447,15772208],[20459,15772208]]],
  ['ABABABABABB','ABAAABAAABB',[[1141,160240],[1153,160240]]]
];
for(const [a,b,expected] of pairs){
 const found=[count(a),count(b)];
 if(JSON.stringify(found)!==JSON.stringify(expected))throw Error(JSON.stringify(found));
 console.log(found);
}
for(let n of [5,6]){
 let changes=new Set();
 for(let m=0;m<3**n;m++){
  let w=0,h=0,k=m;
  for(let i=0;i<n;i++,k=Math.floor(k/3)){
   let d=k%3-1; w+=d*(3**i+1)*2**(n-1-i); h+=d*(i===0?1:2**(i-1));
  }
  if(!w)changes.add(2*h);
 }
 const got=[...changes].sort((a,b)=>a-b).join(',');
 if(got!==(n===5?'0':'-12,0,12'))throw Error(got);
 console.log(got);
}
