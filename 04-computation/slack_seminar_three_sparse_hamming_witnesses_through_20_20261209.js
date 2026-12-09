const rows=[[2,7,1,2],[3,11,1,3],[4,19,1,4],[5,37,1,18],[6,67,1,6],[7,131,1,7],[8,285,1,25],[9,529,1,130],[10,1033,3,10],[11,2053,1,1029],[12,4179,7,2575],[13,8219,1,934],[14,16427,1,15807],[15,32771,1,15],[16,65581,5,41033],[17,131081,1,9300],[18,262183,3,149905],[19,524327,1,264794],[20,1048585,3,20]];
for (const [s,P,a,b] of rows) {
  const n=(1<<s)-1, seen=new Uint8Array(n+1), exp=new Uint32Array(n);
  let x=1;
  for(let j=0;j<n;j++) {
    if(!x||seen[x])throw Error("cycle "+s+" "+j);
    seen[x]=1;exp[j]=x;x<<=1;if(x&(1<<s))x^=P;
  }
  if(x!==1)throw Error("period "+s);
  const orbit=new Set(Array.from({length:s},(_,j)=>1<<j));
  let zeros=0;
  for(let j=0;j<n;j++){
    const zero=(exp[(a*j)%n]^exp[(b*j)%n])===1;
    if(zero!==orbit.has(j))throw Error("zero at "+s+":"+j);
    if(zero)zeros++;
  }
  console.log([s,n,n-s,P.toString(16),a,b,zeros].join(" "));
}