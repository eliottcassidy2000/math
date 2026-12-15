// Squarefree ghost height replay. Binary homogeneous forms use Y=1 to index coefficients.
// https://github.com/eliottcassidy2000/absolute-shtuka/blob/19f3fe3b34b5175f3012079f7d8d292c237d3fbd/notes/roth-carry-squarefree-ghost-frame-with-normalized-height.md
const mul=(f,g)=>{const u=Array(f.length+g.length-1).fill(0n);for(let i=0;i<f.length;i++)if(f[i])for(let j=0;j<g.length;j++)if(g[j])u[i+j]+=f[i]*g[j];return u;};
function pow(f,n){let a=[1n];while(n){if(n&1)a=mul(a,f);n>>=1;if(n)f=mul(f,f);}return a;}
const norm=f=>f.reduce((s,x)=>s+(x<0n?-x:x),0n);
const N=[...Array(211).keys()].filter(n=>n>0&&210%n===0);
const forms=[[1n,1n],[1n,0n,-2n],[-1n,-1n],[3n,-2n,1n],[2n,0n,3n,-1n],[0n,1n,2n,0n,1n],[-2n,2n,-2n]];
let cases=0;
for(const f of forms){let b=new Map([[1,f]]),L=norm(f);for(const n of N.slice(1)){
   const arr=Array((f.length-1)*n+1).fill(0n);
   f.forEach((c,i)=>{arr[i*n]=c;});
   for(const d of N){if(d>=n)break;if(n%d)continue;
     pow(b.get(d),n/d).forEach((v,i)=>{arr[i]-=BigInt(d)*v;});
   }
   let nn=BigInt(n);
   if(arr.some(a=>a%nn))throw Error("integrality failure");
   let c=arr.map(a=>a/nn);
   if(nn*norm(c)>BigInt(n%2?2:3)*L**nn)throw Error("height failure");
   b.set(n,c);cases++;
}}
console.log(cases+" squarefree integral height checks");
