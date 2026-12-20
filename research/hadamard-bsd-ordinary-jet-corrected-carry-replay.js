for(const p of [2,3,5,7]){
const n=2*p*p,P=BigInt(p),m=P**BigInt(n+5), arr=()=>Array(n).fill(0n);
const norm=x=>(x%m+m)%m, add=(a,b)=>a.map((v,i)=>norm(v+b[i]));
const mul=(a,b)=>{const c=arr(); for(let i=0;i<n;i++)if(a[i])for(let j=0;i+j<n;j++)if(b[j])c[i+j]=norm(c[i+j]+a[i]*b[j]);return c;};
const inv=a=>{let b=m,x=1n,y=0n;while(b){const q=a/b; [a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}if(a!==1n)throw Error("nonunit");return norm(x);};
const mon=(i,v)=>{const a=arr();a[i]=v;return a;};
const Y=mon(p,P**BigInt(p-1)), W=mon(p*p,P**BigInt(p*p-p-1));
let F=arr(),H=arr(),D=arr(),E=arr(),unit=1n,val=0;
for(let i=0;i<n;i++){if(i){let k=BigInt(i);while(k%P===0n){val++;k/=P;}unit=norm(unit*k);}
const u=inv(unit);E[i]=norm(u*P**BigInt(i-val));
if(i<p*p){F[i]=E[i];if(i>=p)D[i-p]=norm(BigInt(Math.floor(i/p))*u*P**BigInt(i-val-p+1));}
else H[i-p*p]=norm(u*P**BigInt(i-val-p*p+p+1));}
if(mul(W,H).some((v,i)=>norm(v+F[i])!==E[i]))throw Error("packet");
let B=arr(); for(let i=0;i<n;i++){let v=H[i];for(let j=1;j<=i;j++)v-=D[j]*B[i-j];B[i]=norm(v*inv(D[0]));}
const C=add(Y,mul(W,B));
let f=arr(), cp=mon(0,1n),fac=1n,v=0;
for(let i=0;i<p*p;i++){if(i){let k=BigInt(i);while(k%P===0n){v++;k/=P;}fac=norm(fac*k);}
const r=i%p;f=add(f,mul(mon(r,norm(P**BigInt(r)*inv(fac))),cp));if(r===p-1)cp=mul(cp,C);}
if(f.some((v,i)=>v!==E[i]))throw Error("certificate");console.log({p,width:n,checked:n});}
