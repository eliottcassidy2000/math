// Exhaustive small-board replay of the two-contact screening bank.
let checks=0;
for(let r=1;r<=18;r++)for(let d=1;d<=4;d++){
 const n=123,T=2**Math.ceil(Math.log2(r)),mask=T-r,ph=(T-1)^mask;
 const stencil=Array.from({length:r+1},(_,i)=>i).filter(i=>(i&r)===i);
 let Q=[];for(let i=n-2*T;i<n;i++)for(let t=0;t<d;t++)Q.push([i]);
 for(let p=0;p<T;p++)if((p&ph)===p){
  const C=[];for(let i=p;i<n;i+=T)C.push(i);
  if(C.length%2){const x=C.pop();for(let z=0;z<d;z++)Q.push([x]);}
  if(C.length<=2*d){for(const x of C)for(let z=0;z<d;z++)Q.push([x]);continue}
  for(let j=1;j<=d>>1;j++)for(let i=0;i<C.length;i++)Q.push([C[i],C[(i+j)%C.length]]);
  if(d%2)for(let i=0;i<C.length/2;i++)Q.push([C[i],C[i+C.length/2]]);
  for(let i=0;i<d;i++)Q.push([C[i]]);
 }
 for(let a=0;a<n;a++)for(let b=a+1;b<=n;b++){
  const y=Array(n).fill(0);for(let j=0;j<n;j++){y[j]=Number(j===a||j===b);for(const i of stencil)if(i&&i<=j)y[j]^=y[j-i];}
  const w=Q.reduce((s,R)=>s+R.reduce((t,x)=>t^y[x],0),0);
  if(w<d)throw Error([r,d,a,b,w]);checks++;
 }
}
console.log(checks);
