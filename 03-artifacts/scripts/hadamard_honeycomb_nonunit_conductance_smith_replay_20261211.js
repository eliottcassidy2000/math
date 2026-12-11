// Run using Node.js.
const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>b?gcd(b,a%b):a;
function *choose(n,k,start=0,L=[]){if(!k){yield L;return;}for(let i=start;i<=n-k;i++)yield *choose(n,k-1,i+1,[...L,i]);}
function det(A){let n=A.length,F=1n,S=1n;if(!n)return 1n;A=A.map(r=>r.map(BigInt));for(let i=0;i<n-1;i++){let k=i;while(k<n&&A[k][i]===0n)k++;if(k===n)return 0n;if(k!==i){[A[k],A[i]]=[A[i],A[k]];S=-S;}const p=A[i][i];for(let j=i+1;j<n;j++)for(let k=i+1;k<n;k++)A[j][k]=(p*A[j][k]-A[j][i]*A[i][k])/F;F=p;}return S*A[n-1][n-1];}
function replay(){const sets=[[],[0,1,2,3].map(x=>[x]),[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],[[0,1,2],[0,1,3],[0,2,3],[1,2,3]]];let tests=0,split=0,collided=0;
for(const p of [5n,7n,11n,13n]){const mod=p**16n;const red=x=>(x%mod+mod)%mod;const vp=x=>{x=red(x);let a=0;if(x===0n)return 16;while(x%p===0n){x/=p;a++;}return a;};function inv(x){let [a,b,s,t]=[mod,red(x),0n,1n];while(b){let q=a/b;[a,b]=[b,a-q*b];[s,t]=[t,s-q*t];}if(a!==1n)throw Error('nonunit');return red(s);}
for(let u=1n;u<=7n;u++)for(let v=1n;v<=9n;v++)for(let e=1n;e<=3n;e++){if(u%p===0n||v%p===0n||(u+v)%p===0n)continue;let S=p**e;while(S<=u+v)S+=p**e;while(vp(S)!==Number(e))S+=p**e;const w=S-u-v;
const k=red(2n+w*(u+v)*inv(u*v));const generic=(u-v)%p!==0n;
let z=0n;if(generic){z=red(u*inv(v))%p;for(let P=p;P<mod;P*=p){let found=false;for(let t=0n;t<p;t++){let j=z+t*P;if((j*j+k*j+1n)%(P*p)===0n){z=j;found=true;break;}}if(!found)throw Error('no Hensel root');}}
const X=[[0n,0n,1n,0n],[0n,0n,0n,1n],[red(-u*inv(v)),0n,red(-w*inv(v)),red(S*inv(v))],[0n,red(-v*inv(u)),red(S*inv(u)),red(-w*inv(u))]];
let A=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?1n:0n));let zn=1n;
for(let N=1n;N<=40n;N++){A=A.map(row=>[0,1,2,3].map(j=>red(row.reduce((t,y,i)=>t+y*X[i][j],0n))));zn=red(zn*z);if(N<3n)continue;const B=A.map((r,i)=>r.map((x,j)=>red(x-(i===j?1n:0n))));let prev=0;const ex=[];for(let j=1;j<=3;j++){let m=16;for(const I of sets[j])for(const J of sets[j])m=Math.min(m,vp(det(I.map(i=>J.map(k=>B[i][k])))));ex.push(m-prev);prev=m;}
const a=vp(N), s=vp(S), k0=vp(zn-1n);const expected=(generic?[a+s,k0,k0]:[a,a,a+s]).sort((x,y)=>x-y);if(ex.join()!==expected.join())throw Error(JSON.stringify({p:String(p),u:String(u),v:String(v),w:String(w),N:String(N),ex,expected}));tests++; if(generic)split++;else collided++;}}}return {tests,split,collided};}
console.log(replay()); // {"tests":21888,"split":18012,"collided":3876}
