
const ck=(x,m)=>{if(!x)throw Error(m)};
const X=40000, sp=Array.from({length:X+1},(_,i)=>i);
for(let p=2;p*p<=X;p++)if(sp[p]===p)for(let n=p*p;n<=X;n+=p)if(sp[n]===n)sp[n]=p;
const M=Array.from({length:4},()=>[0n,0n]);
for(let n=1;n<=X;n++){
 let k=n,z=1n,s=1n,ur=1n,sr=1n,top=BigInt(n)**2n;
 while(k>1){
   let p=sp[k],j=0;while(k%p===0){k/=p;j++}
   let t=1n,b=1n,B=1n,C=1n,pn=BigInt(p),neg=p%4===3;
   for(let a=1;a<=2*j;a++){t*=pn;b+=t;B+=(neg&&a%2)?-t:t;if(a%2===0)C+=t;}
   z*=b;s*=B;ur*=p===2?C:b;sr*=p===2?C:B;
 }
 for(let a of [0,n%2?1:2]){M[a][0]+=z-top;M[a][1]+=s-top;}
 M[3][0]+=ur-top;M[3][1]+=sr-top;
}
let shares=M.map(([u,s])=>Number(u-s)/Number(2n*u));
function field(n,q,sgn){
 q=BigInt(q);
 let d=[1n];for(let p of [q,q*q*q,BigInt(sgn)*q*q]){
  d=[...d,0n].map((v,i)=>v-(i?p*d[i-1]:0n))
 }
 let t=[];for(let k=0;k<=n;k++){let h=k===0?1n:k===2?-(q**3n):0n;
  for(let i=1;i<=3&&i<=k;i++)h-=d[i]*t[k-i];t.push(h)
 }
 return t[n]-q**BigInt(3*n)
}
const Fu=field(30,3,1),Fs=field(30,3,-1);
ck(Fs<0n&&Math.abs(Number(Fu-Fs)/Number(2n*Fu)-.65)<1e-10,"field proper share");
const R=x=>{let y=0;for(let [i,j] of [[0,5],[1,4],[2,2],[3,3],[4,1],[5,0]])y|=(x>>i&1)<<j;return y};
function toGraph(x){
 if(x>>2&1)x^=63;
 let a=(x&1)+2*(x>>1&1),b=(x>>5&1)+2*(x>>4&1),f=x>>3&1;
 if(a>b)[a,b]=[b,a];
 let c=[0,0,0,0];
 if(a===b){if(f)c=c.map((_,i)=>+(i!==a));else c[a]=3}
 else {c[a]=c[b]=1;c[f?b:a]++}
 let bit=0,z=0;
 for(let i=0;i<4;i++){bit+=c[i];if(i!==3)z|=1<<bit++}
 return z
}
const masks=new Set(),orbit=new Set();
for(let x=0;x<64;x++){
 const k=Math.min(x,63^x,R(x),63^R(x)),y=toGraph(x);
 ck(y===toGraph(k),"edge-report invariant");
 masks.add(y);orbit.add(k);
}
ck(masks.size===20&&orbit.size===20,"exact twenty");
let count={star:0,path:0,triangleSolo:0};
for(let x of masks){
 const t=[0,0,0,0];let j=0;
 for(let a=0;a<4;a++)for(let b=a+1;b<4;b++,j++)if(x>>j&1){t[a]++;t[b]++}
 const key=t.sort().join(",");
 count[{"0,2,2,2":"triangleSolo","1,1,1,3":"star","1,1,2,2":"path"}[key]]++;
}
const gcd=(a,b)=>b?gcd(b,a%b):a, sizes=[1,2,10,1,9,9,11,5,13,3];
const d=sizes.reduce((a,b)=>a*b/gcd(a,b),1);ck(d===12870,"integral projection denominator");
console.log(JSON.stringify({X,shares,graphs:count,projectorDenominator:d,fieldShare:Number(Fu-Fs)/Number(2n*Fu)}));
