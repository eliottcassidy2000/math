const a=(()=>{
const bin=(n,k)=>{let b=1;for(let i=1;i<=k;i++)b=b*(n-i+1)/i;return b};
const mod=(a,m)=>(a%m+m)%m;
let cases=0,replayed=0;
for(const M of [1,2,3]){
 const u=[M];for(let t=1;t<=4;t++)u[t]=M+u.reduce((s,x,k)=>s+bin(t,k)*x,0);
 const predict=(c,t)=>c.every((x,j)=>
   x>=1+u.slice(0,t).reduce((s,v,k)=>s+bin(c.length-1-j+t,k)*v,0)
     +c.slice(j+1).reduce((s,v,i)=>s+(t?bin(t+i,i+1):0)*v,0));
 const memo=new Map;
 function brute(c,t){
  if(c.some(v=>v<=0))return false;if(!t)return true;
  const key=[t,...c].join(',');if(memo.has(key))return memo.get(key);
  for(let mask=0;mask<2**c.length;mask++)for(let r=0;r<M;r++){
   let ok=false;
   for(let y=1;y<=20&&!ok;y++){
    const a=[...c,y];
    for(let j=c.length-1;j>=0;j--)a[j]+=((mask>>j)&1?1:-1)*a[j+1];
    if(a.some(v=>v<=0)||mod(a[0],M)!==r)continue;
    for(let j=0;j<c.length;j++){if(Math.abs(a[j]-c[j])!==a[j+1])throw Error('fold');replayed++;}
    if(brute(a,t-1))ok=true;
   }
   if(!ok){memo.set(key,false);return false;}
  }
  memo.set(key,true);return true;
 }
 for(let n=1;n<=3;n++)for(let w=0;w<12**n;w++){
  let x=w,c=Array.from({length:n},()=>{let y=x%12+1;x=Math.floor(x/12);return y;});
  for(let t=0;t<=2;t++){if(brute(c,t)!==predict(c,t))throw Error('cone');cases++;}
 }
 for(let x=1;x<=65;x++){if(brute([x],3)!==predict([x],3))throw Error('singleton');cases++;}
 if(M===1&&u.join()!=='1,2,6,26,150')throw Error('Fubini');
}
return {cases,replayed};
})();
const b=(()=>{
const bin=(n,k)=>{let v=1n;for(let j=1;j<=k;j++)v=v*BigInt(n-j+1)/BigInt(j);return v};
let rect=0,charts=0;
for(let M=1;M<=7;M++)for(let t=1;t<=8;t++){
 const U=[1n];for(let n=1;n<=t;n++)U[n]=1n+U.reduce((s,x,j)=>s+bin(n,j)*x,0n);
 const b=[],v=[];
 for(let l=0;l<=40;l++){
  b[l]=1n+BigInt(M)*U.slice(0,t).reduce((s,x,j)=>s+bin(l+t,j)*x,0n);
  v[l]=b[l]+v.reduce((s,x,j)=>s+bin(l-j+t-1,t-1)*x,0n);
  if(l>=t){let z=v[l];for(let j=1;j<=t;j++)z+=2n*BigInt(j%2?-1:1)*bin(t,j)*v[l-j];if(z!==0n)throw Error('pole recurrence');}
  if(t===2&&l===1&&v[l]!==3n+17n*BigInt(M))throw Error('t2');
  rect++;
 }
}
for(let n=2;n<=5;n++)for(let id=0;id<4**n;id++){
 let z=id,c=Array.from({length:n},()=>{let x=z%4;z=Math.floor(z/4);return x+1});
 let ok=true;
 const want=c.every((x,j)=>BigInt(x)>=1n+c.slice(j+1).reduce((s,x,i)=>s+bin(n-1-j,i+1)*BigInt(x),0n));
 for(let mask=0;mask<2**(n*(n-1)/2)&&ok;mask++){
  let r=[c.at(-1)],k=0;
  for(let j=n-2;j>=0&&ok;j--){
   let v=[c[j]];
   for(let i=r.length-1;i>=0;i--)v.unshift(v[0]+(mask>>k++&1?1:-1)*r[i]);
   if(v.some(x=>x<=0))ok=false; r=v;
  }
 }
 if(ok!==want)throw Error('old chart guard');charts++;
}
return {rect,charts};
})();
if(a.cases!==17151||a.replayed!==156308||b.rect!==2296||b.charts!==1360)throw Error("incomplete replay");
console.log({a,b});
