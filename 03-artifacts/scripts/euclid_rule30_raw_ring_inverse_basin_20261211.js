// node euclid_rule30_raw_ring_inverse_basin_20261211.js
for(const n of [1,3,6,12,24,48]){
 const w=Math.min(n,12),q=2**w,blocks=n/w,half=2**(n/2),T=new Uint16Array(4*q);
 for(let a=0;a<q;a++)for(let b=0;b<4;b++){
  let c=b,v=0;
  for(let i=0;i<w;i++){v|=(c>>1)<<i;c=2*(((a>>i)&1)^(c!==0))+(c>>1);}
  T[4*a+b]=4*v+c;
 }
 const pow=Array.from({length:blocks},(_,i)=>q**i),fmt=x=>x.toString(2).padStart(n,"0");
 let F=[0],depth=0,total=1,peak=[0,1],firstDouble=null,last=0,checksum=0;
 while(F.length){
  let G=[],doubles=0,firstWitness;
  for(const x of F){
   let R=0,Y=[],a=pow.map(f=>4*(Math.floor(x/f)%q));
   for(let b=0;b<4;b++){
    let s=b,y=0;
    for(let i=0;i<blocks;i++){let t=T[a[i]+s];y+=(t>>2)*pow[i];s=t&3;}
    R|=s<<(2*b);Y.push(y);if(s===b&&y)G.push(y);
   }
   if(firstDouble===null&&n>1&&x!==0&&x!==2**n-1&&(n%2===1||x%half!==Math.floor(x/half)))for(let j=0;j<4;j++){
    const k=(R>>(2*j))&3;if(k!==j&&((R>>(2*k))&3)===j){doubles++;firstWitness??=fmt(Y[k])+fmt(Y[j]);}
   }
  }
  if(doubles)firstDouble={depth:depth+1,count:doubles,witness:firstWitness};
  depth++;F=G;total+=G.length;checksum=(checksum+depth*G.length)%1000000007;
  if(G.length)last=G[0];
  if(G.length>peak[1])peak=[depth,G.length];
 }
 console.log(JSON.stringify({n,total,height:depth-1,checksum,firstDouble,peak,last:fmt(last)}));
}
