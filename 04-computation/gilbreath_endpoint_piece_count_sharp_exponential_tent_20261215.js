
const C=(n,k)=>{let a=1;for(let j=1;j<=k;j++)a=a*(n-j+1)/j;return a;};
let runs=0;
for(let h=1;h<=10;h++){
 const M=8,T=3,len=2**h*M;
 const fixed=Array.from({length:h},(_,i)=>Array.from({length:i+1},(_,j)=>C(i,j)*2**(h-j-1)*M).reduce((a,b)=>a+b,0));
 let hit=0;
 for(let x=0;x<=len;x++){
  let r=[x,...fixed],prior=true;
  for(let j=0;j<h;j++){
   if(j<h-1&&j>=1&&r.some(v=>!v))prior=false;
   const a=r.slice(1).map((b,i)=>Math.abs(b-r[i]));
   if(j===h-1){if(a[0]!==Math.abs(x%(2*M)-M))throw Error("wrong tent");if(a[0]&&a[0]<=T){if(!prior||r.some(v=>!v))throw Error("premature zero");hit++;}}
   r=a;
  }
  runs++;
 }
 if(hit!==2**h*T)throw Error("slab count mismatch");
}
console.log(JSON.stringify({runs}));
