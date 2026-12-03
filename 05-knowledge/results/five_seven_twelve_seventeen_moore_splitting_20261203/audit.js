{

const check=(u,v)=>{if(JSON.stringify(u)!==JSON.stringify(v))throw Error(JSON.stringify([u,v]));};
const P=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)P.push([a,b]);
const adj=P.map(a=>P.map(b=>a.every(v=>!b.includes(v))?1:0));
const cycles=[];for(let m=0;m<1024;m++){
 const V=P.flatMap((_,i)=>(m>>i&1)?[i]:[]);if(V.length===5&&V.every(u=>V.reduce((s,v)=>s+adj[u][v],0)===2))cycles.push(V);
}
check(cycles.length,12);
const V=cycles[0],W=P.flatMap((_,i)=>V.includes(i)?[]:[i]);
const B=Array.from({length:50},(_,i)=>Array.from({length:50},(_,j)=>i===j?2:(i/10|0)===(j/10|0)?5*adj[i%10][j%10]:1));
const groups=Array.from({length:5},(_,p)=>[V.map(i=>10*p+i),W.map(i=>10*p+i)]).flat();
for(const k of [5,10]){
 const G=k===10?groups:Array.from({length:5},(_,p)=>groups[2*p].concat(groups[2*p+1]));
 for(let i=0;i<k;i++)for(let j=0;j<k;j++)for(const v of G[i])check(G[j].reduce((s,u)=>s+B[v][u],0),50/k+(i===j?7:0));
}
for(let i=0;i<50;i++)for(let j=0;j<50;j++)check(B[i].reduce((s,x,k)=>s+x*B[k][j],B[i][j]),65+(i===j?56:0));
const odd=n=>{let a=1;for(let j=2*n-1;j>=1;j-=2)a*=j;return a;};
const c=(n,k)=>{let a=1;for(let i=1;i<=k;i++)a=a*(n+1-i)/i;return a;};
const counts=Array.from({length:6},(_,s)=>Array.from({length:s+1},(_,j)=>(j%2?-1:1)*c(s,j)*odd(s-j)).reduce((a,b)=>a+b,0));
const result=[6**5,counts.reduce((x,y,i)=>x+c(5,i)*6**i*y,0),counts.reduce((x,y,i)=>x+c(5,i)*6**5*y,0)];
check(counts,[1,0,2,8,60,544]);check(result,[7776,4636945,7348320]);console.log({counts,result});

}
{

const hp=(R)=>{const n=R.length,F=(1<<n)-1,D=new Uint32Array((F+1)*n);for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
for(let S=1;S<=F;S++)for(let i=0;i<n;i++)if(D[S*n+i]){let C=R[i]&~S;while(C){let k=C&-C,j=31-Math.clz32(k);C^=k;D[(S|k)*n+j]+=D[S*n+i];}}return D.slice(F*n).reduce((a,b)=>a+b,0);};
const n=6, edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
function rows(m){let o=Array(n).fill(0);for(const [t,[i,j]] of edges.entries())if(m>>t&1)o[i]|=1<<j;else o[j]|=1<<i;return o;}
let h=Array.from({length:1<<edges.length},(_,m)=>hp(rows(m)));let out=null,c=0;const losses={};
for(let m=0;m<h.length;m++)if(h[m]===5)for(let t=0;t<edges.length;t++)if(h[m^(1<<t)]===17){
 c++;const R=rows(m),[a,b]=edges[t],u=R[a]>>b&1?a:b,v=a+b-u;
let L=0;function walk(x,seen,hit){if(seen===63){if(hit)L++;return;}let q=R[x]&~seen;while(q){const k=q&-q,y=31-Math.clz32(k);q^=k;walk(y,seen|k,hit||x===u&&y===v);}}for(let x=0;x<6;x++)walk(x,1<<x,false);losses[L]=(losses[L]??0)+1;
if(!out)out={m,t,edge:edges[t],rows:rows(m),rev:rows(m^(1<<t))};
}
if(c!==1440||losses[0]!==1440)throw Error('switch census');console.log({c,out,losses});;
}
