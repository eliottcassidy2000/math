
const fact=n=>n<2?1n:BigInt(n)*fact(n-1);
const bit=(x)=>{let n=0;while(x){x&=x-1;n++;}return n;};
for(let n=3;n<=6;n++){
 const p=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)p.push([i,j]);
 const N=p.length,S=1<<N, a=new Float64Array(S),e=new Int32Array(n);
 function h(z){
  e.fill(0);for(let k=0;k<N;k++){const [i,j]=p[k];if(z>>k&1)e[j]|=1<<i;else e[i]|=1<<j;}
  const t=new Uint16Array((1<<n)*n);
  for(let v=0;v<n;v++)t[(1<<v)*n+v]=1;
  for(let f=1;f<1<<n;f++)for(let v=0;v<n;v++)if(t[f*n+v]){
    let b=e[v]&~f;while(b){const q=b&-b,w=31-Math.clz32(q);t[(f|q)*n+w]+=t[f*n+v];b^=q;}
  }
  let g=0;for(let v=0;v<n;v++)g+=t[((1<<n)-1)*n+v];return g;
 }
 for(let z=0;z<S;z++)a[z]=h(z);
 for(let b=1;b<S;b<<=1)for(let o=0;o<S;o+=b*2)for(let i=0;i<b;i++){const u=a[o+i],v=a[o+i+b];a[o+i]=u+v;a[o+i+b]=u-v;}
 const V=Array(n).fill(0n);
 for(let z=1;z<S;z++)if(a[z]){
   const d=bit(z);if(d&1)throw Error('odd degree');V[d>>1]+=BigInt(a[z])**2n;
   if(d===2){const [s,t]=p.filter((_,i)=>z>>i&1);let dot=0;for(let j=0;j<n;j++)dot+=(+(s[0]===j)-+(s[1]===j))*(+(t[0]===j)-+(t[1]===j));
     if(BigInt(a[z])*BigInt(n*(n-1))!==-2n*BigInt(a[0])*BigInt(dot))throw Error('incidence wedge');}
 }
 for(let m=1;m*2<n;m++){
   const l=n-2*m;let B=Array(m+1).fill(0n);B[0]=1n;
   for(let j=0;j<l;j++){const C=B.slice();for(let i=0;i<=m;i++)for(let k=1;i+k<=m;k++)C[i+k]+=2n*B[i];B=C;}
   if(V[m]*fact(n)!==BigInt(a[0])**2n*fact(l)*B[m])throw Error('variance ledger');
 }
 console.log([n,S,Array.from(V,String).filter(x=>x!=='0')]);
}
