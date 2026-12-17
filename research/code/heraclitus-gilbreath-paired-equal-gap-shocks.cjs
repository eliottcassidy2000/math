function prime(n){if(!(n&1))return n===2;for(let p=3;p*p<=n;p+=2)if(n%p===0)return false;return n>1;}
function gaps(p0){if(!prime(p0))throw Error("bad prime");const a=[];let p=p0;for(let n=p0+2;a.length<135;n+=2)if(prime(n)){a.push(n-p);p=n;}return a}
function limits(arr,indices){const b=Int32Array.from(arr),a=new Uint8Array(b.length);for(const j of indices)a[j]=1;let onset=0;for(let len=b.length;len>8;len--)for(let i=0;i<len-1;i++){
 const x=a[i]-a[i+1],y=b[i]-b[i+1];a[i]=x!==0;if(x){b[i]=x*y;onset=Math.max(onset,-b[i]);}else b[i]=Math.abs(y);
}
return [Array.from(a.slice(0,8)),Array.from(b.slice(0,8)),onset];}
function fold(arr,indices,T){const b=Int32Array.from(arr);for(const j of indices)b[j]+=T;for(let len=b.length;len>8;len--)for(let i=0;i<len-1;i++)b[i]=Math.abs(b[i+1]-b[i]);return Array.from(b.slice(0,8));}
for(const p of [62312617,71475221]){const d=gaps(p);let hist=Array(9).fill(0),lastY=-1,on=0,lo=Infinity,only=[],zeroMin=[],stableMin=[];for(let j=8;j<=126;j++)for(let k=j+1;k<=126;k++){
 let s=[j,k], [a,b,t]=limits(d,s);if(a.some(Boolean)||JSON.stringify(b)!==JSON.stringify(fold(d,s,t)))throw Error([p,s,a,b,t]);
 const h=b.filter(v=>v!==0).length;hist[h]++;on=Math.max(on,t);
 if(h===0){only.push([j,k,t]);if(t<lo){lo=t;stableMin=[[j,k,t]]}else if(t===lo)stableMin.push([j,k,t]);}
}console.log(JSON.stringify({p,hist,on,lo,stableMin,only:only.slice(0,12)}));}

for(const [p,j,k,limit] of [[62312617,11,13,92],[71475221,94,96,144]]){const d=gaps(p),diff=[];for(let T=0;T<=limit;T++){const v=fold(d,[j,k],T);if(v.some(Boolean))diff.push(T);}console.log({p,j,k,limit,diff});}