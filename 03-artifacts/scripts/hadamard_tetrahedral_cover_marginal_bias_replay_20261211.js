// Run using Node.js.
function *words(L,A=[]){if(!L.length){yield A;return;}for(let i=0;i<L.length;i++)yield *words(L.filter((_,j)=>i!==j),[...A,L[i]]);}
function cycles(P){let types=[],used=new Set;for(let i=0;i<P.length;i++)if(!used.has(i)){let k=0,j=i;do{used.add(j);j=P[j];k++;}while(j!==i);types.push(k);}return types;}
function one(P){let j=P[0],k=1;while(j!==0){j=P[j];k++;}return k===P.length;}
function gcd(a,b){return b?gcd(b,a%b):a;}
function run(){const out=[];let ver=0;for(let n=3;n<=8;n++){const X=Array.from({length:n},(_,j)=>(j+1)%n);const C=[...words(X.filter(i=>i!==0))].map(p=>{p=[0,...p];let z=[];for(let i=0;i<n;i++)z[p[i]]=p[(i+1)%n];return z;});const bins=[1n];for(let j=1;j<n;j++)bins.push(bins.at(-1)*BigInt(n-j)/BigInt(j));const den=bins.reduce((x,y)=>x*y,1n),cnt=[];for(const Y of C){const W=Y.map(y=>X[y]);let a=Array(n+1).fill(0n);a[0]=1n;for(const k of cycles(W)){const b=a.slice();for(let j=k;j<=n;j++)a[j]+=k%2?b[j-k]:-b[j-k];}for(let j=1;j<n;j++)a[j]-=a[j-1];const N=BigInt(C.length)*bins.reduce((s,b,j)=>s+a[j]*(den/b),0n), D=BigInt(n)*den;if(N%D!==0n)throw Error("nonintegral");cnt.push(N/D);if(n<=7){let z=0n;for(const Z of C){let P=[];for(let j=0;j<n;j++)P[Z[j]]=W[j];if(one(P))z++;}if(z!==N/D)throw Error("mismatch");ver++;}}
const K=BigInt(C.length),total=cnt.reduce((x,y)=>x+y,0n);let a=cnt.reduce((x,y)=>x+(K*y>total?K*y-total:total-K*y),0n), b=2n*K*total,d=gcd(a,b);out.push({n,total:String(total),TV:String(a/d)+"/"+String(b/d)});}return {out,ver};}
console.log(run());
