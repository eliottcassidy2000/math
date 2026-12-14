"use strict";
function pow2(k){let p=1;while(p<k)p*=2;return p;}
function pascal(a){for(let s=1;s<a.length;s*=2)for(let i=0;i<a.length;i++)if(i&s)a[i]^=a[i^s];return a;}
function solveCycle(pay,k){
 const P=pay.length;
 if(k===0)return pay.map(()=>0);
 if(k===P)return pay.map(x=>x[1]<x[0]?1:0);
 const h=P/2,red=[],choices=[];
 for(let i=0;i<h;i++){
  const a=pay[i],b=pay[i+h];
  if(k<=h){red.push([a[0]+b[0],a[1]+b[1]]);continue;}
  const p=a[1]+b[1]<a[0]+b[0]?1:0;
  const q=a[1]+b[0]<a[0]+b[1]?1:0;
  choices.push([p,q]);red.push([a[p]+b[p],a[q]+b[q^1]]);
 }
 const x=solveCycle(red,k<=h?k:k-h);
 if(k<=h)return [...x,...x];
 const first=x.map((b,i)=>choices[i][b]);
 return [...first,...x.map((b,i)=>first[i]^b)];
}
function kernel(price,k){
 const P=pow2(k),pay=Array.from({length:P},()=>[0,0]);
 for(let i=0;i<price.length;i++)for(let z=0;z<2;z++)pay[i%P][z]+=price[i][z];
 const word=solveCycle(pay,k), bits=price.map((_,i)=>word[i%P]);
 return {bits,cost:bits.reduce((s,b,i)=>s+price[i][b],0)};
}
function rebase(price,base,k){
 const shift=price.map((w,i)=>base[i]?[w[1],w[0]]:w);
 const z=kernel(shift,k);return {cost:z.cost,bits:z.bits.map((v,i)=>v^base[i])};
}
function partial(price,r,d){
 let v=1;while(d%(2*v)===0)v*=2;const s=r+v,k=d-v;
 let best={cost:Infinity};
 if(k===0)return kernel(price,s);
 for(let mask=0n;mask<(1n<<BigInt(k));mask++){
  const a=Array(d).fill(0);let j=0;
  for(let h=v;h<d;h++){a[h]=Number((mask>>BigInt(j++))&1n);a[h%v]^=a[h];}
  const res=rebase(price,price.map((_,i)=>a[i%d]),s);if(res.cost<best.cost)best=res;
 }
 return best;
}
function exact(price,r,d){
 if(d===1)return kernel(price,r+1);
 const N=price.length,M=N-r,g=Array(d).fill(-1);let o=0;
 for(let i=0;i<d;i++)if(g[i]===-1){g[i]=o;g[(M-1-i+d)%d]=o++;}
 let best={cost:Infinity};
 for(let mask=0n;mask<(1n<<BigInt(o));mask++){
  const y=Uint8Array.from({length:M},(_,i)=>Number((mask>>BigInt(g[i%d]))&1n));
  const x=new Uint8Array(N);x.set(pascal(y),r);
  const res=rebase(price,pascal(x),r);if(res.cost<best.cost)best=res;
 }
 return best;
}
function derivative(xs,r){let a=xs;for(let i=0;i<r;i++)a=a.slice(1).map((b,j)=>b^a[j]);return a;}
function condition(xs,r,d,full){const y=derivative(xs,r),m=y.length;
 if(y.some((b,i)=>i>=d&&b!==y[i-d]))return false;
 return !full||y.every((b,i)=>b===y[m-1-i]);
}
function brute(price,r,d){
 let ans=[Infinity,Infinity];for(let mask=0;mask<2**price.length;mask++){
  const x=price.map((_,i)=>(mask>>i)&1),cost=x.reduce((s,b,i)=>s+price[i][b],0);
  if(condition(x,r,d,false))ans[0]=Math.min(ans[0],cost);
  if(condition(x,r,d,true))ans[1]=Math.min(ans[1],cost);
 }return ans;
}
let state=3497671,checks=0;
function draw(m){state=(1664525*state+1013904223)>>>0;return (state>>>7)%m;}
for(let n=3;n<=10;n++)for(let d=1;d<n;d++)for(let r=0;r<n-d;r++)for(let t=0;t<6;t++){
 const price=Array.from({length:n},()=>[draw(11),draw(11)]),a=partial(price,r,d),b=exact(price,r,d);
 const z=brute(price,r,d);
 if(a.cost!==z[0]||b.cost!==z[1]||!condition(a.bits,r,d,false)||!condition(b.bits,r,d,true))throw Error([n,r,d,z,a,b]);
 checks++;
}
const N=2e6,B=new Uint8Array(N+1),tape=[];let last=0;
for(let i=3;i<=N;i+=2)if(!B[i]){
 if(last)tape.push(((i-last)/2)%2);
 last=i;if(i*i<=N)for(let j=i*i;j<=N;j+=2*i)B[j]=1;
}
const raw=tape.slice(0,100001).map(x=>[x,1-x]);
const primeAdjacent=[0,1,2,3,7,15,30,31,63,127,255,256,511,1023].map(r=>[r,exact(raw,r,1).cost]);
const H=[12,3,6,6,3,12],primePacketDerivatives=[];
let row=H;while(row.length){primePacketDerivatives.push([row[0],row.at(-1)]);row=row.slice(1).map((v,i)=>Math.abs(v-row[i]));}
const driver=primePacketDerivatives.map(x=>x[0]);
const spacingSix=[0,3].map(p=>Array.from({length:10},(_,i)=>driver.reduce((x,e)=>Math.abs(x-e),p+6*i)));
console.log(JSON.stringify({checks,primeAdjacent,primePacketDerivatives,spacingSix}));
