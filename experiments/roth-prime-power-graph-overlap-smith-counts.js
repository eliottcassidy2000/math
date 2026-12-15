// Brute force finite module counts for the graph-overlap Smith profile.
const mul=(f,g,m)=>{let a=Array(f.length+g.length-1).fill(0);for(let i=0;i<f.length;i++)for(let j=0;j<g.length;j++)a[i+j]=(a[i+j]+f[i]*g[j])%m;return a;};
const divides=(c,f,m)=>{let a=c.slice();for(let j=a.length-1;j>=f.length-1;j--){let l=a[j],i=j-f.length+1;for(let s=0;s<f.length;s++)a[i+s]=((a[i+s]-l*f[s])%m+m)%m;}return a.every(v=>v===0);};
const v=(n,p)=>{if(!n)return Infinity;let j=0;while(n%p===0){n/=p;j++;}return j;};
let checks=0;
for(const [p,km,Dm] of [[2,3,4],[3,2,3]])for(let k=1;k<=km;k++)for(let D=0;D<=Dm;D++)for(const f of [[1,1],p===2?[1,1,1]:[1,0,1]]){
 const d=f.length-1,m=p**k;
 for(let r=0;r<=3;r++){
 let prop=[1];for(let i=0;i<r;i++)prop=mul(prop,f,m);
 const cnt=Array(k+1).fill(0), cutoff=Array.from({length:D+1},(_,j)=>p**Math.max(0,k-1-Math.min(v(j,p),v(D-j,p))));
 for(let t=0;t<m**(D+1);t++){
  let z=t;const c=Array.from({length:D+1},()=>{let e=z%m;z=(z-e)/m;return e});
  if(c.some((x,j)=>x%cutoff[j]))continue;
  if(!divides(c,prop,m))continue;
  let a=Math.min(k,...c.map(x=>v(x,p)));
  for(let i=0;i<=a;i++)cnt[i]++;
 }
 let exp=0;
 for(let i=k;i>=0;i--){
  if(i<k){const b=p**(k-1-i);exp+=D%b?0:Math.max(0,D/b-d*Math.ceil(r/b)+1);}
  if(cnt[i]!==p**exp)throw Error([p,k,D,d,r,i,cnt[i],exp]);
  checks++;
 }
}
}
console.log(checks+" finite graph-overlap layer counts");
