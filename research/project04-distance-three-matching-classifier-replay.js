const cyclic=(n)=>Array.from({length:n},(_,i)=>[i,(i+1)%n]);
function valid(n,M,z){
 const C=cyclic(n);
 // For each consecutive proper block, test its unique alternating sign word.
 for(let p=0;p<n;p++){
  const rank=Array.from({length:n},(_,i)=>(i-p+n)%n);
  for(let len=1;len<n;len++){
   if(z>=0 && rank[z]<len)continue;
   if(!M.some(([i,j])=> (rank[i]<len)!==(rank[j]<len)||
          rank[i]<len&&rank[j]<len&&(rank[i]-rank[j])%2===0))return false;
  }
 }
 const full=(F)=>M.filter(([i,j])=>{
  const a=Math.min(i,j),b=Math.max(i,j);
  return ((b-a)-F.filter(f=>a<=f&&f<b).length)%2===0;
 }).length;
 if(z>=0)return C.every(([i])=>full([i])>=1);
 if(full([])<3)return false;
 return C.every(([i])=>C.every(([j])=>i>=j||full([i,j])>=1));
}
function brute(n,M,z){
 const G=cyclic(n).concat(M),x=new Int8Array(n);
 for(let a=0;a<3**n;a++){
  let m=a,p=0;
  for(let i=0;i<n;i++){x[i]=m%3-1;m=Math.floor(m/3);p|=Math.abs(x[i]);}
  if(!p)continue;
  let hits=+(z>=0&&x[z]!==0);
  for(const [i,j] of G)hits+=+(x[i]+x[j]!==0);
  if(hits<3)return false;
 }
 return true;
}
function* match(n,A) {
 if(!A.length){yield [];return;}
 const [i,...rest]=A;
 for(let j of rest)if(j-i!==1 && j-i!==n-1)
  for(let tail of match(n,rest.filter(k=>k!==j)))yield [[i,j],...tail];
}
let results={};
for(const n of [5,6,7,8,9,10]){
 const z=n%2?0:-1,A=Array.from({length:n},(_,i)=>i).filter(i=>i!==z);
 let total=0,good=0;
 for(const M of match(n,A)){let ok=valid(n,M,z);if(ok!==brute(n,M,z))throw Error(JSON.stringify([n,M]));total++;good+=+ok;}
 results[n]=[total,good];
}
for(let n=7;n<=61;n++){
 if(n===8)continue;
 let M=[],z=n%2?0:-1;
 if(n%2){for(let j=1;j<n;j+=2)M.push([2*j%n,2*(j+1)%n]);}
 else if(n%4===0){for(let i=0;i<n;i+=4)M.push([i,i+2],[i+1,i+3]);}
 else {
   M.push([0,n/2]);
   for(const b of [0,n/2])for(let j=1;j<n/2;j+=2)M.push([(b+2*j)%n,(b+2*(j+1))%n]);
 }
 if(!valid(n,M,z))throw Error(JSON.stringify([n,M]));
}
console.log(results);
