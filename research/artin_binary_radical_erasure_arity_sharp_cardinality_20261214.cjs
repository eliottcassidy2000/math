// Check the sharp consecutive-band orbit polynomials by independent tail sums.
function mul(a,b){let c=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]+=x*y));return c;}
function bin(n,k){if(k<0||k>n)return 0n;let s=1n;for(let j=1;j<=k;j++)s=s*BigInt(n-j+1)/BigInt(j);return s;}
let checked=0;
for(let L=1;L<=12;L++)for(let j=2;j<=15;j++){
 let O=[-2n,1n];for(let i=0;i<j-1;i++)O=mul(O,[-1n,1n]);for(let s=2;s<=L;s++)O=mul(O,[-1n,2n**BigInt(s-1)]);
 let card=0n,estimate=2n*3n**BigInt(j-1);for(let s=2;s<=L;s++)estimate*=2n**BigInt(s)+1n;
 O.forEach((v,h)=>{if(v>0n)card+=v*2n**BigInt(h);});
 if(card!==estimate)throw Error("minimum cardinality");
 for(let d=0;d<O.length;d++){
   let tail=0n;O.forEach((v,h)=>{for(let i=d;i<=h;i++)tail+=v*bin(h,i);});
   if((tail!==0n)!==(j<=d&&d<j+L))throw Error("missing ranks");
 }
 for(let t=0;t<=L+1;t++){
   const hMax=O.length-1;const avg=O.reduce((s,v,h)=>s+v*2n**BigInt(h+(hMax-h)*t),0n);
   if((avg===0n)!==(t<=L))throw Error("tuple moment");
 }
 checked++;
}
console.log({checked});