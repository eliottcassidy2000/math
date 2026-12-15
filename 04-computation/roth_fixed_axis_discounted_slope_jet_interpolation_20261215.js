let state=204703,checks=0;
const rng=n=>((state=(Math.imul(state,1664525)+1013904223)>>>0)%n);
const mod=(a,p)=>((a%p)+p)%p;
function mul(a,b,p){let c=Array(a.length+b.length-1).fill(0);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]=mod(c[i+j]+x*y,p)));return c;}
function jet(a,t,m,p){let r=Array(m).fill(0);for(let i=a.length-1;i>=0;i--){for(let j=m-1;j>0;j--)r[j]=mod(t*r[j]+r[j-1],p);r[0]=mod(t*r[0]+a[i],p);}return r;}
function rank(A,p){A=A.map(x=>[...x]);let k=0;for(let j=0;j<(A[0]?.length??0);j++){const i=A.findIndex((r,i)=>i>=k&&r[j]);if(i<0)continue;[A[i],A[k]]=[A[k],A[i]];for(let i=k+1;i<A.length;i++){if(!A[i][j])continue;let a=A[k][j],b=A[i][j];for(let u=j;u<A[i].length;u++)A[i][u]=mod(a*A[i][u]-b*A[k][u],p);}k++;}return k;}
for(let z=0;z<2222;z++){
 let p=[5,7,11,13][rng(7)%4], f=[1],d=1+rng(6),s=1+rng(p-1),N=rng(20),k=rng(8),t=1+rng(p-1),R=[];
 for(let i=0;i<d;i++)f=mul(f,[mod(-rng(p),p),1],p);
 for(let i=0;i<s;i++)R.push([(i+t)%p,1+rng(5)]);
 let fK=[1],rows=[];for(let j=0;j*d<=N;j++){if(j>=k)for(let i=0;i<=N-j*d;i++)rows.push(R.flatMap(([a,m])=>jet([...Array(i).fill(0),...fK],a,m,p)));fK=mul(fK,f,p);}
 let M=R.map(([a,m])=>{let j=jet(f,a,d+1,p).findIndex(x=>x);return [m,j]});
 let Q=M.reduce((s,[m,v])=>s+Math.max(0,m-k*v),0);
 let r=rank(rows,p),want=Math.min(Q,Math.max(0,N-k*d+1));
 if(r!==want)throw Error(JSON.stringify({p,f,N,k,R,r,want}));
 checks++;
 let index=0;for(const [m,v] of M)for(let j=0;j<m;j++){
 let e=Array(R.reduce((s,[a,b])=>s+b,0)).fill(0);e[index++]=1;
 const possible=rank([...rows,e],p)===r;
 // Only the top coordinate is a pure separator without lower jet constraints on the quotient.
 if(j===m-1){const want=j>=k*v&&N-k*d>=Q-1;if(possible!==want)throw Error(JSON.stringify({N,k,R,Q,m,v,j,r}));checks++;}
 }
}
console.log(checks+" exact ranks and top-jet separators");
