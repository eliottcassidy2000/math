const mod=(n,p)=>((n%p)+p)%p;
const fac=n=>{let a=1n;for(let j=2;j<=n;j++)a*=BigInt(j);return a};
const test=(P,m,s)=>{
const p=BigInt(P), coeff=Array.from({length:m},()=>Array(m));
for(let i=0;i<m;i++)for(let j=0;j<m;j++){
  let a=[1n];
  for(let l=0;l<m;l++)if(l!==i){const b=Array(a.length+1).fill(0n);for(let k=0;k<a.length;k++){b[k]+=BigInt(j-l)*a[k];b[k+1]+=BigInt(s)*a[k]}a=b}
  coeff[i][j]=a.map((x,k)=>{
  let d=BigInt(k+1)*fac(i)*fac(m-1-i)*((m-1-i)%2?-1n:1n);while(d%p===0n){if(x%p!==0n)throw Error("nonintegral");x/=p;d/=p}
  let v=1n;while(mod(d*v,p)!==1n)v++;return Number(mod(x*v,p));});
}
const bins=new Map();
for(let w=0;w<P**m;w++){
 let z=w;const t=Array.from({length:m},()=>{const a=z%P;z=Math.floor(z/P);return a});
 const y=coeff.map(row=>row.reduce((v,a,j)=>{let b=0;for(let k=a.length-1;k>=0;k--)b=(b*t[j]+a[k])%P;return (v+b*t[j])%P},0)).join(",");
 bins.set(y,(bins.get(y)||0)+1)
}
const L=P**Math.floor(Math.log(m-1)/Math.log(P));
const count=s===L?P**L*((P+1)/2)**(m-L):P**m;
if(bins.size!==count||[...bins.values()].some(x=>(x&(x-1))!==0))throw Error("wrong count");
return [P,m,s,P**m,count];
};
console.log([[3,2,1],[3,4,3],[3,5,3],[3,6,3],[5,2,1],[7,2,1],[3,6,9]].map(a=>test(...a)));
