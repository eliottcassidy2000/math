const P=200000,M=3000000,s=new Uint8Array(M+1),a=[];
for(let p=2;p<=M&&a.length<P;p++)if(!s[p]){if(p>2)a.push((p>>1)&1);if(p*p<=M)for(let v=p*p;v<=M;v+=p)s[v]=1;}
if(a.length!==P)throw Error("short prime tape");
const out=[];
for(const n of [8,16,32]){
 const m=n/2,counts=[[0,0],[0,0]];
 for(let j=0;j+n<=a.length;j++)for(let k=0;k<2;k++){
  const b=Array.from({length:n},(_,i)=>{let v=0;if(k)return a[j+i]^a[j+(i+m)%n];for(let l=0;l<m;l++)v^=a[j+(i+l)%n];return v});
  if(b[0]&&!b[n-1]){let q=0;for(let l=1;l<=2;l++)for(let i=0;i<n-l;i++)q^=b[i]&(1-b[i+l]);counts[k][q]++;}
 }
 out.push({n,at:m-1,counts});
}
const expect=[{n:8,at:3,counts:[[24856,24853],[49958,0]]},{n:16,at:7,counts:[[24939,25374],[50077,0]]},{n:32,at:15,counts:[[25183,25465],[50147,0]]}];
if(JSON.stringify(out)!==JSON.stringify(expect))throw Error("census differs");
console.log(out);
