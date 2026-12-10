const ok=(a,m)=>{if(!a)throw Error(m);};
function bh(A,h){
 const seen=new Set();
 function go(k,i,x){
  if(!k){if(seen.has(x))return false;seen.add(x);return true;}
  for(let j=i;j<A.length;j++)if(!go(k-1,j,x+A[j]))return false;
  return true;
 }
 return go(h,0,0);
}
let sidon=0,triple=0,boards=0;
for(let n=2;n<=4;n++)for(let mask=1;mask<1<<(1<<n);mask++){
 const A=Array.from({length:1<<n},(_,j)=>j).filter(j=>mask>>j&1);
 boards++;
 if(!bh(A,2))continue;
 sidon++;
 let viable=[new Map()],width=1;
 for(let j=0;j<=n;j++){
  const S=2**(n-j), byPrefix=new Map();
  for(const a of A){
   const p=Math.floor(a/S),s=a%S;
   let arr=byPrefix.get(p);if(!arr)byPrefix.set(p,arr=[]);arr.push(s);
  }
  const groups=new Map();
  for(const arr of byPrefix.values()){
   const k=arr.join(",");groups.set(k,(groups.get(k)??0)+1);
  }
  for(const [k,c] of groups)if(c>=2)ok(!k.includes(","),"a live rectangle was not excluded");
  width=Math.max(width,groups.size);
 }
 ok(A.length<=width*(2*n+1),"width bound");
 if(!bh(A,3))continue;
 triple++;
 for(let j=1;j<n;j++){
  const S=2**(n-j),adj=Array.from({length:1<<j},()=>[]);
  for(const a of A)adj[Math.floor(a/S)].push(a%S);
  const path=new Set();
  for(let p=0;p<adj.length;p++)for(let q=0;q<adj.length;q++)if(p!==q)
   for(const s of adj[p])if(adj[q].includes(s))
    for(const t of adj[q])if(t!==s){const k=[p,t].join(",");ok(!path.has(k),"two distinct length-three paths");path.add(k);}
 }
}
for(let n=1;n<=25;n++)ok(bh(Array.from({length:n},(_,i)=>4**i),3),"power example");
console.log({boards,sidon,triple});