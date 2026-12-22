// Exact modular Smith replay for clustered odd-prime cyclic seam.
const calc=(()=>{
function calc(p,k,s,bs,B=200){let P=BigInt(p),mod=P**BigInt(B),norm=x=>(x%mod+mod)%mod;
let g=[1n];for(let b of bs){let h=Array(g.length+1).fill(0n);for(let i=0;i<g.length;i++){h[i]=norm(h[i]-BigInt(b)*g[i]);h[i+1]=norm(h[i+1]+g[i])}g=h}
const mul=(a,b)=>{let t=Array(2*k-1).fill(0n);for(let i=0;i<k;i++)for(let j=0;j<k;j++)t[i+j]=norm(t[i+j]+a[i]*b[j]);for(let i=2*k-2;i>=k;i--){let v=t[i];for(let j=0;j<k;j++)t[i-k+j]=norm(t[i-k+j]-v*g[j])}return t.slice(0,k)};
let U=Array(k).fill(0n);U[0]=1n;let V=U.slice();if(k===1)V[0]=norm(1n-g[0]);else V[1]=1n;for(let a=0;a<s;a++){let W=U;for(let b=0;b<p;b++)W=mul(W,V);V=W}V[0]=norm(V[0]-1n);let M=Array.from({length:k},()=>Array(k).fill(0n));let Y=Array(k).fill(0n);if(k===1)Y[0]=norm(-g[0]);else Y[1]=1n;for(let i=0;i<k;i++){for(let j=0;j<k;j++)M[j][i]=V[j];V=mul(V,Y)}
function val(x){if(!x)return B;let v=0;while(x%P===0n){x/=P;v++}return v}
function inv(a){let b=mod,x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y]}if(a!==1n)throw Error("nonunit");return norm(x)}
let out=[];for(let i=0;i<k;i++){let best=B,bi=i,bj=i;for(let u=i;u<k;u++)for(let v=i;v<k;v++){let z=val(M[u][v]);if(z<best){best=z;bi=u;bj=v}}if(best===B){while(out.length<k)out.push(B);break}out.push(best);[M[i],M[bi]]=[M[bi],M[i]];for(let u=0;u<k;u++)[M[u][i],M[u][bj]]=[M[u][bj],M[u][i]];let pp=P**BigInt(best),q=inv(M[i][i]/pp);for(let u=i+1;u<k;u++){let r=norm(M[u][i]/pp*q);for(let v=i+1;v<k;v++)M[u][v]=norm(M[u][v]-r*M[i][v]);M[u][i]=0n}}
return out}
return calc})();
function pred(p,k,s,H){let r=1,up=p,a=[];while(r<=s&&up/p<k){let e=up-up/p,m=k-up/p,q=Math.floor(m/e),u=m%e;for(let i=0;i<e-u;i++)if(q>0)a.push(q+s-r);for(let i=0;i<u;i++)a.push(q+1+s-r);up*=p;r++}a.push(H+s);while(a.length<k)a.push(0);return a.sort((a,b)=>a-b)}
let count=0;for(let p of [3,5,7])for(let k=1;k<=40;k++)for(let s=0;s<=4;s++){let bs=Array.from({length:k},(_,i)=>p**(1+(i+k)%3)*(1+p*i));let H=bs.reduce((a,b)=>{while(b%p===0){a++;b/=p}return a},0);let actual=calc(p,k,s,bs,200),expected=s?pred(p,k,s,H):Array(k-1).fill(0).concat(H);if(actual.join()!=expected.join()){throw Error(JSON.stringify({p,k,s,actual,expected}))}count++}console.log(count+" exact Smith checks");
