function f(N){
const a=new Uint8Array(N+1);a.fill(1,2);for(let i=2;i*i<=N;i++)if(a[i])for(let j=i*i;j<=N;j+=i)a[j]=0;
let p=[];for(let i=3;i<=N;i++)if(a[i])p.push(i);const g=p.slice(1).map((x,i)=>(x-p[i])/2);
const rows=new Map(), gcd=(x,y)=>y?gcd(y,x%y):x, best=new Map();let pairs=0;
for(let i=0;i+2<g.length;i++){
  const [a,b,c]=[g[i],g[i+1],g[i+2]]; if(!(a<b&&b<c&&c<2*b))continue;const d=gcd(a,b);
  const key=[d,b,c].join(), x=rows.get(key)??[new Map(),new Map()];rows.set(key,x);
  const z=(a<=2*b-c)?0:1;if(!x[z].has(a))x[z].set(a,p[i]);
}
for(const [k,[lo,hi]] of rows){let [d,b,c]=k.split(',').map(Number);for(const [a,P] of lo)for(const [A,Q] of hi){
 if((A-a)%(2*d))continue;
 pairs++;for(let m=2;m<=A-a;m++)if((A-a)%m===0&&!best.has(m))best.set(m,{P,Q,a,A,b,c,d});
}}
return {N,pairs,best:[...best].sort((a,b)=>a[0]-b[0])};}
console.log(JSON.stringify(f(4000000)));
