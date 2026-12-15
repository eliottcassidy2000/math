const assert=(x)=>{if(!x)throw Error("orbit mismatch")}; let tests=0;
const v=(x,n)=>x?Math.log2(x&-x):n;
for(let n=1;n<=7;n++)for(let r=1;r<=5;r++)for(let s=1;s<=r;s++){
 let N=2**n, seen=new Set(), sizes=new Map();
 for(let x=0;x<N;x++)for(let y=0;y<N;y++){
  const i=n-Math.min(v(x,n),v(y,n)), k=Math.min(n,r+v(x,n),s+v(y,n));
  const q=2**k, key=k+":"+(x%q)+":"+(y%q);
  if(!seen.has(key)){seen.add(key);sizes.set(i,(sizes.get(i)||0)+1)}
 } 
 assert(sizes.get(0)===1);for(let i=1;i<=n;i++){assert(sizes.get(i)===3*2**(Math.min(i,r)+Math.min(i,s)-2));tests++}
}
console.log(tests);
