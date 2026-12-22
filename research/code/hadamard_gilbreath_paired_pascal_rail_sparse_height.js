
function pop(n){let c=0;while(n){n&=n-1;c++}return c}
function zeta(f,k){let a=f.slice();for(let b=1;b<(1<<k);b*=2)for(let j=0;j<a.length;j++)if(j&b)a[j]^=a[j^b];return a}
function valid(a,b,k){let M=1<<(k-1),w=Array.from({length:M},(_,j)=>+((a&j)===a)^+((b&j)===b));return !w[0]&&!w.some((x,j)=>j&&x&&w[j-1])}
function pred(a,b){if((a&1)&&(b&1))return true;if(!(a&1)&&!(b&1))return false;let u=(a&1?b:a)>>1,v=(a&1?a:b)>>1;return u!==0&&(u&v)===v&&(v&(u&-u))!==0}
function count(k){let M=1<<(k-1),n=0;for(let a=0;a<M;a++)for(let b=a+1;b<M;b++){let s=valid(a,b,k),p=pred(a,b);if(s!==p)throw Error('pair law '+[k,a,b,s,p]);if(s)n++}let e=M/2*(M/2-1)/2+(3**(k-2)-1)/2;if(n!==e)throw Error('count');return n}
function val(k,I){let R=0,len=0;for(let b=0;b<k;b++)if(I>>b&1){R+=2**len-1;len=0}else len++;return R+2**len}
function minR(k,t){let q=Math.floor((k-t)/(t+1)),r=(k-t)%(t+1);return (t+1+r)*2**q-t}
for(let k=2;k<=10;k++)console.log('pairs',k,count(k))
for(let k=2;k<=15;k++)for(let t=0;t<k;t++){let best=Infinity;for(let m=0;m<1<<k;m++)if(pop(m)===t)best=Math.min(best,val(k,m));if(best!==minR(k,t))throw Error('R');}
for(let k=2;k<=10;k++){let n=1<<k,M=n/2,checks=0;for(let a=0;a<M;a++)for(let b=a+1;b<M;b++){if(!pred(a,b))continue;let t0=new Uint8Array(M);t0[a]=t0[b]=1;let h=zeta(t0,k-1),F=new Uint8Array(M);if(a+1<M)F[a+1]=1;if(b+1<M)F[b+1]=1;let R=zeta(F,k-1),p=0;for(let j=0;j<M;j++){if(p!==R[j])throw Error('shift');p^=h[j]}checks++}console.log('shift',k,checks)}


function scan(limit){let size=(limit>>1)+1,mark=new Uint8Array((size+7)>>3);const isp=i=>!(mark[i>>3]>>(i&7)&1),set=i=>mark[i>>3]|=1<<(i&7);set(0);for(let p=3;p*p<=limit;p+=2)if(isp(p>>1))for(let z=p*p;z<=limit;z+=2*p)set(z>>1);
let P=new Uint32Array(Math.ceil(limit/Math.log(limit)*1.3));let q=0;for(let p=5;p<=limit;p+=2)if(isp(p>>1))P[q++]=p;
let n=q-2,G=new Int32Array(q-1),D=new Int32Array(n),R=new Uint32Array(n+1);for(let i=0;i<q-1;i++)G[i]=(P[i+1]-P[i])/2;for(let i=0;i<n;i++)D[i]=G[i+1]-G[i];R[n]=n;for(let i=n-1;i>=0;i--)R[i]=D[i]?i:R[i+1];
let out=[];for(let k=2;k<=9;k++){let N=1<<k,counts={},first={},maxN=0,total=0;for(let i=0;i+N<=n;i++){let x=R[i]-i;if(x<2||x>=N||x%2)continue;let H=Math.abs(D[i+x]);if(H%3===0)continue;let f=new Uint8Array(N),ok=true,prev=false,sgn=Math.sign(D[i+x]),pulses=0;
for(let j=x;j<N;j+=2){let a=D[i+j],b=D[i+j+1];if(Math.abs(a)!==Math.abs(b)||a&&Math.abs(a)!==H||a&&prev){ok=false;break}if(a){f[j]=f[j+1]=1;pulses++;}prev=!!a}
if(!ok)continue;
let c=G[i],offset=0,sign=Math.sign(D[i+x]),active=0;
for(let j=0;j<N;j++){let expect=P[i]+2*c*j+2*offset;if(P[i+j]!==expect)throw Error('rail fail '+JSON.stringify({i,j,N,c,H,expect,actual:P[i+j]}));if((j&1)&&f[j]){offset+=sign*H;sign=-sign;active++}}
if(c%3)throw Error('c');
for(let b=1;b<N;b*=2)for(let j=0;j<N;j++)if(j&b)f[j]^=f[j^b];let S=Array.from(f).flatMap((v,j)=>v?[j]:[]);if(!S.length||S.some(j=>j&1))throw Error('even');let t=S.length;counts[t]=(counts[t]??0)+1;first[t]??={p:P[i],c,H,S,active};total++}
out.push({N,total,counts,first});}
return {limit,q,out}}
console.log(scan(100000000))
