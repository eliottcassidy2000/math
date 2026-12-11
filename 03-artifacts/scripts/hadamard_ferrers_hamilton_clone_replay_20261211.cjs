// Node.js. Exact all-Ferrers replay through t=5.
const assert=require("node:assert/strict");
function* interleave(t,l=0,r=0,w=[]){
  if(l===t&&r===t){yield w;return;}
  if(l<t)yield* interleave(t,l+1,r,[...w,l]);
  if(r<t)yield* interleave(t,l,r+1,[...w,t+r]);
}
const side=(u,t)=>+(u>=t);
function ham(w,t){
 const n=w.length+1,m=1<<n,S=n-1;
 const gt=(a,b)=>a===S?side(w[b],t)===0:b===S?side(w[a],t)===1:a<b;
 const dp=Array.from({length:m},()=>Array(n).fill(0));
 for(let a=0;a<n;a++)dp[1<<a][a]=1;
 for(let U=1;U<m;U++)for(let a=0;a<n;a++)if(dp[U][a])
   for(let b=0;b<n;b++)if(!(U>>b&1)&&gt(a,b))dp[U|1<<b][b]+=dp[U][a];
 return dp[m-1].reduce((a,b)=>a+b,0);
}
function polynomial(w,t,weight){
 const coeff=new Map(),add=(e,c)=>coeff.set(e,(coeff.get(e)||0)+c);
 add(0,+!side(w[0],t)+side(w.at(-1),t));
 for(let j=1;j<w.length;j++)if(side(w[j-1],t)&&!side(w[j],t))add(0,1);
 for(let i=0;i<w.length;i++)if(!side(w[i],t)){
   let e=0;
   for(let j=i+1;j<w.length;j++){
     const a=weight[w[i]],b=weight[w[j]];
     if(side(w[j],t)){add(e,1);add(e+a,-1);add(e+b,-1);add(e+a+b,1);}
     e+=b;
   }
 }
 return coeff;
}
let n=0,decoded=0;
const read=(w,t,m)=>[...polynomial(w,t,Array.from({length:2*t},(_,i)=>i===2*t-1?m:1))].reduce((h,[e,c])=>h+(BigInt(c)<<BigInt(e)),0n);
for(let t=1;t<=5;t++){
 const offset=1n<<BigInt(2*t+1),seen=new Set();
 for(const w of interleave(t)){
   const h=read(w,t,2*t+1),q=(h+offset/2n)/offset;
   assert(!seen.has(h));seen.add(h);
   const h1=ham(w,t);
   const p=w.indexOf(2*t-1);
   assert.equal(read(w,t,1),BigInt(h1));
   // Duplicate the last right vertex as a consecutive transitive clone.
   // Directly count the two-clone witness with the corresponding contact.
   assert.equal(read(w,t,2),BigInt(ham([...w.slice(0,p),w[p],...w.slice(p)],t)));
   assert.equal((read(w,t,2)-BigInt(h1))/2n,q);
   let u=q,k=0,back=[];
   while(k<t-1||u){
      const bit=Number(u&1n);back.push(bit);
      if(!bit)k++;
      u>>=1n;
   }
   assert.equal(back.reverse().join(""),w.slice(0,p).map(i=>+(i<t)).join(""));
   n++;decoded+=w.length;
 }
}
console.log({boards:n,decodedRailPositions:decoded});
