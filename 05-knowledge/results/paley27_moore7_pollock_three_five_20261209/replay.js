
const ck=(x,msg)=>{if(!x)throw Error(msg)};
const mod=(x,p)=>(x%p+p)%p;
function prime(p){return {q:p,add:(x,y)=>mod(x+y,p),sub:(x,y)=>mod(x-y,p),mul:(x,y)=>mod(x*y,p)}}
function F27(){
 const q=27,d=Array.from({length:q},(_,x)=>[x%3,(x/3|0)%3,x/9|0]);
 const enc=d=>mod(d[0],3)+3*mod(d[1],3)+9*mod(d[2],3);
 const add=(x,y)=>enc(d[x].map((v,i)=>v+d[y][i])),sub=(x,y)=>enc(d[x].map((v,i)=>v-d[y][i]));
 function mul(x,y){let v=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)v[i+j]+=d[x][i]*d[y][j];
 for(let k=4;k>=3;k--){v[k-3]-=v[k];v[k-2]+=v[k];v[k-1]-=v[k]}
 return enc(v)
 }
 return {q,add,sub,mul}
}
function tools(F){
 const {q,mul,add}=F, chi=Array(q).fill(-1);chi[0]=0;for(let x=1;x<q;x++)chi[mul(x,x)]=1;
 const pow=(x,n)=>{let z=1;while(n--)z=mul(z,x);return z};
 const T=x=>add(add(x,pow(x,3)),pow(x,9));
 return {chi,pow,T}
}
function chart(F){
 const {q,add,sub,mul}=F,{chi}=tools(F),N=2*q*q,r=(q-1)/2;
 let G=Array.from({length:N},()=>[]);
 for(let x=0;x<q;x++)for(let y=0;y<q;y++){
   let p=x*q+y,l=q*q+p;
   for(let z=0;z<q;z++){
     if(chi[sub(z,y)]===1)G[p].push(x*q+z);
     if(chi[sub(z,y)]===-1)G[l].push(q*q+x*q+z);
     let b=sub(y,mul(x,z)),to=q*q+z*q+b;
     G[p].push(to);G[to].push(p);
   }
 }
 const d=1-q*(4+chi[sub(0,1)]);
 for(let i=0;i<N;i++){
   ck(G[i].length===q+r,"degree");
   let hit=new Int32Array(N);
   for(let j of G[i]){
     hit[j]+=4;
     for(let k of G[j])hit[k]+=4;
   }
   hit[i]+=d;
   for(let j=0;j<N;j+=q)for(let k=j+1;k<j+q;k++)ck(hit[k]===hit[j],"fiber-zero quadratic identity");
 }
 if(q===5)for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
   const adjacent=G[i].includes(j);
   const common=G[i].filter(x=>G[j].includes(x)).length;
   ck(common===+!adjacent,"Moore incidence");
 }
 return {q,N,r}
}
const F=F27(),{chi,pow,T}=tools(F),{mul,add,sub}=F;
const gates=[[],[],[]];
for(let t=0;t<27;t++)if(chi[sub(t,1)]===1&&chi[t]===-1){
  const a=T(t);gates[a].push(t);
  const R=pow(sub(1,t),25);
  ck(R===(a===0?t:a===2?pow(t,3):pow(t,9)),"paley rebase phase");
  if(a!==0)ck(T(sub(1,t))===3-a,"swap packets");
}
ck(gates.map(a=>a.length).join(",")==="1,3,3","seven ports");
for(let x=0;x<27;x++)for(let y=0;y<27;y++){
 const row=Array(9).fill(0);
 for(let m=0;m<27;m++)row[3*T(m)+T(sub(y,mul(x,m)))]++;
 for(let j=0;j<9;j++){
  const c=j/3|0,e=j%3;
  const expected=x<3?(mod(x*c+e,3)===T(y)?9:0):3;
  ck(row[j]===expected,"mixed trace carry")
 }
}
function fanoHS(){
 const p=[1,2,3,4,5,6,7];
 const lines=p.flatMap(a=>p.filter(b=>b>a&&(a^b)>b).map(b=>[a,b,a^b]));
 let planes=new Map(),mask=xs=>xs.reduce((a,b)=>a|(1<<(b-1)),0);
 function walk(a,used,par){
   if(a.length===7){
     if(!par){
       let m=lines.map(L=>mask(L.map(x=>a[x-1]))).sort((a,b)=>a-b);
       planes.set(m.join(","),m);
     }return;
   }
   for(let x of p)if(!(used>>(x-1)&1))walk([...a,x],used|(1<<(x-1)),par^(a.filter(y=>y>x).length&1))
 }
 walk([],0,0);const B=[...planes.values()];ck(B.length===15,"Fano even orbit");
 const triples=p.flatMap(a=>p.filter(b=>b>a).flatMap(b=>p.filter(c=>c>b).map(c=>mask([a,b,c]))));
 const G=Array.from({length:50},()=>[]);
 const edge=(u,v)=>{G[u].push(v);G[v].push(u)};
 for(let i=0;i<35;i++){
  for(let j=0;j<i;j++)if(!(triples[i]&triples[j]))edge(15+i,15+j);
  for(let j=0;j<15;j++)if(B[j].includes(triples[i]))edge(j,15+i);
 }
 for(let i=0;i<50;i++)for(let j=0;j<i;j++)ck(G[i].length===7&&G[i].filter(t=>G[j].includes(t)).length===+!G[i].includes(j),"Fano graph Moore");
 const g=x=>((x&1)?1:0)^((x&2)?4:0)^((x&4)?6:0);
 const shift=m=>mask(p.filter(x=>m>>(x-1)&1).map(g));
 const root=B.findIndex(L=>L.join(",")===lines.map(mask).sort((a,b)=>a-b).join(","));
 const q=G[root].map(y=>G[root].indexOf(15+triples.indexOf(shift(triples[y-15]))));
 ck(q.every((j,i)=>j>=0&&q[q[j]]===i)&&q.filter((j,i)=>j===i).length===1,"Fano rooted action 1+3+3");
 return {planes:B.length,ports:q}
}
const fam=[n=>n*(n+1)*(n+2)/6,n=>n**3,n=>n*(2*n*n+1)/3,n=>n*(5*n*n-5*n+2)/2,n=>n*(9*n*n-9*n+2)/2];
const stencils=[[1,0,0],[1,4,1],[1,2,1],[1,8,6],[1,16,10]];
for(let n=1;n<=100;n++)for(let i=0;i<5;i++)ck(fam[i](n)===stencils[i].reduce((a,b,j)=>a+b*fam[0](n-j),0),"cubic stencil");
const budgets=[];
for(let M of [3,9,27,81,243]){
 let row=[];
 for(let f of fam){
   let S=new Set(Array.from({length:3*M},(_,n)=>mod(f(n),M))),C=new Set([0]),k=0;
   for(;C.size<M;){let D=new Set();for(let x of C)for(let y of S)D.add((x+y)%M);C=D;k++}
   row.push(k)
 }budgets.push([M,row]);if(M>3)ck(row.join(",")==="1,4,1,2,1","solid budgets");
}

const fourth=[];
for(let a=0;a<3;a++){
 const t=gates[a][0],tri=[0,1,t], v=Array(8).fill(0);
 for(let x=0;x<27;x++)if(!tri.includes(x))v[tri.reduce((u,y,i)=>u|((chi[sub(x,y)]===1)<<i),0)]++;
 ck(v[7]===[3,4,2][a]&&v.every((d,i)=>d===([0,3,5,6].includes(i)?6-v[7]:v[7])),"fourth vertex parity");
 fourth.push(v);
}

const ans={fourth,charts:[chart(prime(3)),chart(prime(5)),chart(F)],gates,fano:fanoHS(),budgets};
console.log(JSON.stringify(ans));
