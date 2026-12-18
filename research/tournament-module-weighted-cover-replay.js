
function profile(n,mask){
 const out=new Uint32Array(n);let t=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,t++)if(mask>>t&1)out[i]|=1<<j;else out[j]|=1<<i;
 const N=1<<n,dp=Array.from({length:N},()=>new Uint32Array(n)),H=new Uint32Array(N);
 for(let i=0;i<n;i++)dp[1<<i][i]=1;
 for(let s=1;s<N;s++){
  for(let i=0;i<n;i++)if(dp[s][i]){
   H[s]+=dp[s][i];let z=out[i]&~s;while(z){let b=z&-z;z-=b;dp[s|b][31-Math.clz32(b)]+=dp[s][i];}
  }
 }
 const C=Array.from({length:N},()=>new Uint32Array(n+1));C[0][0]=1;
 for(let s=1;s<N;s++){const b=s&-s;
  for(let u=s;u;u=(u-1)&s)if(u&b)for(let j=1;j<=n;j++)C[s][j]+=H[u]*C[s^u][j-1];}
 return Array.from(C[N-1]).slice(1);
}

const a=profile(5,40),b=profile(5,76);
if(JSON.stringify([a,b])!=='[[15,39,33,10,1],[15,45,35,10,1]]')throw Error("profiles");
const obs=a=>3*a[0]+2*a[1];
if(obs(a)!==123||obs(b)!==135)throw Error("triangle");
function stirling(a,j){let S=[1,0,0,0];for(let i=0;i<a;i++)S=S.map((v,k)=>k*v+(S[k-1]??0));return S[j];}
for(let n=1;n<=6;n++)for(let i=0;i<2**(n*(n-1)/2);i++){
 const [h,p=0,q=0]=profile(n,i);
 if((q-stirling(n,3)-(n%2)*(p-stirling(n,2)))%4!==0)throw Error("mod 16 compression");
}
console.log("Exhaustive through six vertices; exact readout replay passed.");
