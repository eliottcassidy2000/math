// node euclid_rule30_trit_eventual_basins_20261211.js [maxWidth=14]
const maxWidth=Number(process.argv[2]||14);
function run(n){
 const N=3**n,P=Array.from({length:n},(_,i)=>3**i),A=new Int32Array(N),deg=new Int32Array(N);
 for(let b=0;b<N;b++){let z=0,x=b,t=x%3,first=t===2;for(let i=0;i<n;i++){x=(x/3)|0;const q=i===n-1?first:x%3===2;z+=(((t!==0)^q)?2:+(t===2))*P[i];t=x%3;}A[b]=z;deg[z]++;}
 const Q=new Int32Array(N);let last=0;for(let i=0;i<N;i++)if(!deg[i])Q[last++]=i;
 for(let j=0;j<last;j++){let y=A[Q[j]];if(!--deg[y])Q[last++]=y;}
 const pred=new Int32Array(N),phase=new Int32Array(N),W=new Int32Array(N),dist=new Int32Array(N);
 for(let i=0;i<N;i++)if(deg[i]){pred[A[i]]=i;phase[i]=i;W[i]=1;}
 let D=0;for(let j=last-1;j>=0;j--){let x=Q[j],y=A[x];const p=pred[phase[y]];phase[x]=p;W[p]++;D=Math.max(D,dist[x]=dist[y]+1);}
 let best=0,bi=0,num=0;for(let i=0;i<N;i++)if(W[i]>=best){if(W[i]>best){best=W[i];bi=i;num=0;}num++;}
 let per=1;for(let t=A[bi];t!==bi;t=A[t])per++;
 let L=[2,1];for(let j=2;j<=n;j++)L[j]=L[j-1]+L[j-2];
 let hom=[W[(N-1)/2],W[N-1]];
 if(hom[0]!==L[n]+4*+(n%4===0)||hom[1]!==1+(n%2===0?2**(1+n/2):0)+4*+(n%4===0))throw Error(n);
 return {n,D,recurrent:N-last,best,num,word:bi.toString(3).padStart(n,"0"),per,hom,zero:W[0]};
}
for(let n=1;n<=maxWidth;n++)console.log(JSON.stringify(run(n)));
