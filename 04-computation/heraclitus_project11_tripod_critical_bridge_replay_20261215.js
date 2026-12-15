const C=(n,k)=>{if(k<0||k>n)return 0;let a=1;for(let i=1;i<=k;i++)a=a*(n+1-i)/i;return Math.round(a);};
let paths=0,bridges=0;
function walk(n,c=0,h=0,i=-1,S=0,m=0,M=0){
 if(n===0)return;
 for(let a=0;a<3;a++){
  let y=h? h+(a===i?1:-1):1,j=h?i:a;
  if(!y)j=-1;
  const X=j===0?y:-y,T=S+(a===0?1:-1),u=Math.min(T,m),R=T-u,G=Math.max(M,-X);
  if(X>R||X<R-G||Math.abs(y-R)>G)throw Error([a,c,X,T,R,G]);
  paths++;walk(n-1,c+1,y,j,T,u,G);
 }
}
walk(11);
for(let n=1;n<=13;n++){
 const H=new Map();
 for(let z=0;z<2**n;z++){
  let S=0,m=0;for(let i=0;i<n;i++){S+=z>>i&1?1:-1;m=Math.min(m,S);}
  const a=H.get(S)||Array(n+1).fill(0);a[S-m]++;H.set(S,a);
 }
 for(const [d,a] of H)for(let h=Math.max(0,d)+1;h<=n;h++){
  if(a.slice(h).reduce((s,e)=>s+e,0)!==C(n,(n+2*h-d)/2))throw Error([n,d,h,a]);
  bridges++;
 }
}
console.log({paths,bridges});
