let seed=521,steps=0;const rnd=n=>{seed=(Math.imul(seed,1103515245)+12345)>>>0;return (seed>>>9)%n;};
for(let t=0;t<120;t++){
 const n=2+rnd(4),a=Array.from({length:n},()=>1+rnd(40)),S=a.reduce((s,x)=>s+x,0),T=rnd(S+1),C=BigInt(2*S+T+6);
 const m=[];for(let j=0;j<n;j++){const p=C**BigInt(j+1);m.push(p+BigInt(a[j]),p);}
 const goal=m.reduce((s,x)=>s+x,0n)-BigInt(T)-Array.from({length:n},(_,i)=>C**BigInt(i+1)).reduce((s,x)=>s+x,0n);
 const direct=[];for(let u=0;u<1<<n;u++)if(a.reduce((sum,x,j)=>sum+((u>>j&1)?x:0),0)===T)direct.push(u);
 const found=[],x=[];function test(j,V,B){
  if(j===2*n){steps++;if(V!==goal)return;if(B!==n)throw Error('balance');
   let mask=0;for(let i=0;i<n;i++){if(x[2*i]+x[2*i+1]!==1||x[2*i]<0||x[2*i+1]<0)throw Error('digits');if(x[2*i]===0)mask|=1<<i;}
   found.push(mask);return;}
  for(let s=-1;s<=1;s++){x.push(s);test(j+1,V+BigInt(s)*m[j],B+s);x.pop();}
 }
 test(0,0n,0);found.sort((a,b)=>a-b);if(String(found)!==String(direct))throw Error([a,T,found,direct]);
}
console.log(steps);
