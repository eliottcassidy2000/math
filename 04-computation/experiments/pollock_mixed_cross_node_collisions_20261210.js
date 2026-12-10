const F=[[81n,0n,6n,0n,1n],[0n,0n,-140n,0n,25n],[0n,0n,310n,0n,25n]];
F[1][0]=256n;F[2][0]=841n;
const C=[[1n],[1n,1n],[1n,2n,1n],[1n,3n,3n,1n],[1n,4n,6n,4n,1n]];
for(let a=1;a<3;a++){const out=Array(5).fill(0n);for(let i=0;i<=4;i++)for(let j=0;j<=i;j++)out[j]+=F[a][i]*C[i][j]*(-4n)**BigInt(i-j);F[a]=out;}
function resultant(f,g){let A=Array.from({length:8},(_,i)=>Array.from({length:8},(_,j)=>(i<4?f:g)[j-i%4]??0n));let d=1n,sgn=1n;
for(let k=0;k<7;k++){let p=k;while(p<8&&A[p][k]===0n)p++;if(p===8)return 0n;if(p!==k){[A[p],A[k]]=[A[k],A[p]];sgn=-sgn;}
for(let i=k+1;i<8;i++)for(let j=k+1;j<8;j++)A[i][j]=(A[i][j]*A[k][k]-A[i][k]*A[k][j])/d;
d=A[k][k];for(let i=k+1;i<8;i++)A[i][k]=0n;}return A[7][7]*sgn;}
function factor(n){if(n<0)n=-n;let f=[];for(let d=2n;d*d<=n;d++)if(n%d===0n){let k=0;while(n%d===0n){k++;n/=d;}f.push([String(d),k]);}if(n>1n)f.push([String(n),1]);return f;}
console.log(F.map(x=>x.map(String)));
for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){let r=resultant(F[i],F[j]),f=factor(r);console.log([i,j,String(r),f]);}

const P=[7,17,23,83,113,947,1163,2281], pairs=[[0,1],[0,2],[1,2]];
const md=(a,p)=>(a%p+p)%p;
function value(f,x,p){return f.reduceRight((t,v)=>md(t*x+v,p),0n);}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a;}
function inv(a,p){let v=0n,w=1n,b=p,c=md(a,p);while(c){const d=b/c;[b,c]=[c,b-d*c];[v,w]=[w,v-d*w];}if(b!==1n)throw Error("not invertible");return md(v,p);}
function roots(f,p){return Array.from({length:Number(p)},(_,i)=>BigInt(i)).filter(x=>value(f,x,p)===0n);}
function lift(f,x,p,k){const d=f.slice(1).map((v,i)=>v*BigInt(i+1));const u=inv(value(d,x,p),p);let q=p;for(let j=1;j<k;j++){const nxt=q*p,y=value(f,x,nxt)/q;x+=q*md(-y*u,p);q=nxt;}return x;}
const den=[1n,1n,5n], num=[3n,-6n,-1n], shift=[0n,0n,4n], slopeN=[-1n,1n,5n],slopeD=[18n,9n,6n];
function node(Pair,w,p){
 let [i,j]=pairs[Pair], U=md(num[i]*inv(den[i],p),p),V=md(num[j]*inv(den[j],p),p);
 const t=md(w-shift[i]-shift[j],p);
 if(!t)throw Error("central node");
 const a=md((t*t+U-V)*inv(2n*t,p),p), b=md(t-a,p);
 if(md(a*a-U,p)!==0n||md(b*b-V,p)!==0n)throw Error("wrong address");
 const D=md(-a*b*slopeN[i]*slopeN[j]*inv(slopeD[i]*slopeD[j],p),p);
 let e=1n;for(let k=0n;k<(p-1n)/2n;k++)e=e*D%p;
 return e===1n?"+":"-";
}
const T=[];
for(const pp of P){const p=BigInt(pp);for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)for(const w of roots(F[i],p))if(value(F[j],w,p)===0n){
 const a=lift(F[i],w,p,6),b=lift(F[j],w,p,6); let q=p,h=0;while(md(a-b,q)===0n&&h<6){q*=p;h++;}
 T.push([pp,i,j,Number(md(w*inv(27n,p),p)),h,node(i,w,p)+node(j,w,p),Number(md(a*inv(27n,p*p),p*p)),Number(md(b*inv(27n,p*p),p*p))]);
}}
const want=[[83,0,1,29,1,"-+",5673,6752],[83,0,1,73,1,"+-",1650,2729],[947,0,1,858,1,"-+",362612,593680],[1163,0,1,1075,1,"+-",490698,123190],[2281,0,2,165,1,"++",2203611,3747848]];
if(JSON.stringify(T)!==JSON.stringify(want))throw Error("collision chart");
const target=["13280229089530641","33205566943789056","5911052539306640625"];
const results=pairs.map(([i,j])=>resultant(F[i],F[j]));
if(JSON.stringify(results.map(String))!==JSON.stringify(target))throw Error("resultant");
const primes=[...new Set(results.flatMap(factor).map(([x])=>Number(x)).filter(p=>p>5))].sort((a,b)=>a-b);
if(JSON.stringify(primes)!==JSON.stringify(P))throw Error("prime list");
console.log(T);
