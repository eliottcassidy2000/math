const mod=(x,p)=>(x%p+p)%p;
const inv=(x,p)=>{for(let y=1;y<p;y++)if(mod(x*y,p)===1)return y;throw Error("nonunit")};
const mul=(A,B,p,W)=>{const C=Array(W+1).fill(0);for(let i=0;i<=W;i++)for(let j=0;j+i<=W;j++)C[i+j]=mod(C[i+j]+A[i]*B[j],p);return C};
function rank(M,p){const a=M.map(x=>x.slice());let r=0;for(let j=0;j<(a[0]?.length||0)&&r<a.length;j++){
 const i=a.findIndex((x,k)=>k>=r&&x[j]);if(i<0)continue;[a[i],a[r]]=[a[r],a[i]];
 const y=inv(a[r][j],p);for(let k=j;k<a[r].length;k++)a[r][k]=mod(a[r][k]*y,p);
 for(let i2=r+1;i2<a.length;i2++){const z=a[i2][j];for(let k=j;k<a[i2].length;k++)a[i2][k]=mod(a[i2][k]-z*a[r][k],p);}r++;
}return r}
let checks=0;
for(const p of [3,5,7,11,13,17,19,23])for(let W=1;W<p;W++){
 const z=Array.from({length:W+1},(_,k)=>k===1?1:0),one=z.map((_,i)=>i===0?1:0);
 const L=z.map((_,i)=>i?mod(-inv(i,p),p):0);
 for(let a=0;a<=Math.min(7,W);a++)for(let b=0;b<=Math.min(6,W);b++){
  const M=[];let x=one;
  for(let i=0;i<=a;i++){let y=x;for(let j=0;j<=b;j++){M.push(y);y=mul(y,L,p,W)}x=mul(x,z,p,W)}
  if(rank(M,p)!==Math.min(W+1,(a+1)*(b+1)))throw Error("rank");
  checks++;
 }
}

console.log({checks});
