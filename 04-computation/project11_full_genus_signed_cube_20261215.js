function mod(n,m){return (n%m+m)%m}
function cyclic(N,t){
 let k=Math.ceil(Math.log2(N)),R=2**(k-1),base=Array.from({length:k-1},(_,i)=>2**i);
 if(N===2*R&&t%2===0)return [...base,R,mod(t-(N-1),N)];
 for(let s=0;s<R;s++){
   const d=mod(t-(R-1)+2*s,N);
   if(N-R<=d&&d<=R)return [...base.map((v,i)=>s>>i&1?-v:v),d];
 }
 throw Error([N,t]);
}
function check(ds,t,word){
 const pack=x=>x.join(","),z=ds.map(()=>0),add=(x,y)=>x.map((v,i)=>mod(v+y[i],ds[i]));
 let S=new Map([[pack(z),z]]),total=z;
 for(const w of word){if(w.some(x=>!Number.isInteger(x)))throw Error('nonintegral vector');total=add(total,w);for(const x of [...S.values()]){const y=add(x,w);S.set(pack(y),y);}}
 if(S.size!==ds.reduce((a,b)=>a*b,1)||pack(total)!==pack(t))throw Error([ds,t,word,S.size,total]);
}
function twopower(ds,t){
 const r=Math.log2(ds.reduce((a,b)=>a*b,1));
 if(r===1)return [t.slice()];
 let i=ds.findIndex(m=>m>2);
 if(i<0)i=ds.findIndex((m,j)=>m>1&&t.some((v,l)=>l!==j&&v!==0));
 const h=ds.map((m,j)=>i===j?m/2:0),q=ds.map((m,j)=>i===j?m/2:m);
 const qt=t.map((x,j)=>mod(x,q[j]));
 const W=twopower(q,qt);
 const total=t.map((_,j)=>mod(W.reduce((s,v)=>s+v[j],0)+h[j],ds[j]));
 if(total[i]!==t[i])W[0][i]=mod(W[0][i]+h[i],ds[i]);
 return [...W,h];
}
let cy=0,dy=0;
for(let n=2;n<=160;n++)for(let t=0;t<n;t++){
 const w=cyclic(n,t);check([n],[t],w.map(v=>[v]));cy++;
 const k=Math.ceil(Math.log2(n));if(w.length!==k+ +(n===2**k&&t%2===0))throw Error("length");
}
for(const ds of [[2],[8],[4,2],[8,2],[4,4],[8,8],[2,2,2,2],[16,4,2],[8,4,4]]){
 const N=ds.reduce((a,b)=>a*b,1);
 for(let x=0;x<N;x++){let y=x,t=ds.map(d=>{const i=y%d;y=(y-i)/d;return i;});if(!t.some(x=>x%2))continue;
  const W=twopower(ds,t);check(ds,t,W);if(W.length!==Math.log2(N))throw Error("length");dy++;
 }
}
console.log({cy,dy});
