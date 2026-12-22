let binMemo=new Map,lagMemo=new Map;
function qb(n,k){if(k<0||k>n)return 0n;k=Math.min(k,n-k);let key=n+","+k;if(binMemo.has(key))return binMemo.get(key);let a=1n,b=1n;for(let i=0;i<k;i++){a*=((1n<<BigInt(n-i))-1n);b*=((1n<<BigInt(i+1))-1n);}if(a%b)throw Error("qbinom");let z=a/b;binMemo.set(key,z);return z}
function lag(d){if(lagMemo.has(d))return lagMemo.get(d);let a=1n;for(let i=1;i<=d;i++)a*=((1n<<BigInt(i))+1n);lagMemo.set(d,a);return a;}
const memo=new Map;
function count(g,N,f){
 if(N<=1)return 1n;
 let key=g+","+N+":"+f.slice(1,N+1).join(",");if(memo.has(key))return memo.get(key);
 let r=f[N],d=g-r,hi=Math.floor(N/2)+1,ell=new Int32Array(N+2);ell[1]=g;ell[N]=r;let ans=0n;
 function build(j,hprev,kprev,ways){
  if(j<hi){let hp=hprev-kprev,dp=d-kprev;
   let L=ways*(1n<<BigInt(hp*(2*dp-hp+1)/2))*lag(dp-hp);
   for(let i=2;i<hi;i++)ell[i]=g-f[N+1-i]+ell[N+1-i];
   let ff=new Int32Array(N+1);
   for(let i=1;i<N;i++){ff[i]=f[i]-ell[i]+ell[i+1];if(ff[i]<0||i>1&&ff[i]>ff[i-1])throw Error("quotient")}
   if(ff[N-1]+ff[1]!==2*g)throw Error("duality "+[g,N,...ff]);
   ans+=L*count(g,N-1,ff);return;
  }
  let h=f[j]-r,a=h-hprev;for(let b=0;b<=a;b++){let k=kprev+b;if(k>d)continue;ell[j]=r+k;build(j-1,h,k,ways*qb(a,b)*(1n<<BigInt(b*(hprev-kprev))));}
 }
 build(N-1,0,0,1n);memo.set(key,ans);return ans;
}
function C(n,k){if(k<0||k>n)return 0;let a=1;for(let i=1;i<=k;i++)a=a*(n-i+1)/i;return a}
let out=[];for(let m=3;m<=7;m++){let g=1+(m-3)*2**(m-2),N=m-1,f=new Int32Array(N+2);for(let j=N;j>=1;j--){let e=j,b=e*C(m,e+1)-C(m-1,e-1);f[j]=b+f[j+1];}let ans=count(g,N,f),g2=new Int32Array(N);for(let j=1;j<=N-2;j++)g2[j]=f[j+1];let through=lag(g)*count(g,N-2,g2);let sz=String(ans),th=String(through);let frac=Number(th.slice(0,16))/Number(sz.slice(0,16))*10**(th.length-Math.min(16,th.length)-sz.length+Math.min(16,sz.length));out.push({m,g,N,digits:sz.length,head:sz.slice(0,35),tail:sz.slice(-35),throughDigits:th.length,throughFrac:frac,ans:m<=5?sz:undefined,memo:memo.size});}
console.log(out);