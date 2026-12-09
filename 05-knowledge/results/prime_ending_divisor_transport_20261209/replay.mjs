// Run with node replay.mjs. Integer lower sums use 10^15 fixed-point units.
const N=2_000_000, S=10n**15n, sums=Array(20).fill(0n);
const spf=new Int32Array(N+1), rs=new Int32Array(N+1), e=new Uint8Array(N+1);
for(let p=2;p<=N;p++) if(!spf[p]) for(let k=p;k<=N;k+=p) if(!spf[k]) spf[k]=p;
rs[1]=1;
for(let n=1;n<=N;n++){
  if(n>1){
    const p=spf[n], k=n/p;
    e[n]=spf[k]===p ? e[k]+1 : 1;
    rs[n]=rs[k]*(e[n]%2?p:1);
  }
  if(n%2 && n%5) sums[n%20]+=S/(BigInt(n)*BigInt(rs[n]));
}
const f=i=>Number(sums[i])/Number(S);
const err=(6+Math.log(N))/N+N/Number(S);
for(const d of [1,3,7,9]){
  const p=f(d%4===1?d:d+10), q=f(d%4===3?d:d+10);
  for(const B of [1,7/4]){
    const plus=B*p-Number(d===1),minus=B*q;
    if(Math.abs(plus-minus)<=B*err) throw Error("uncertified sign");
    if((minus>plus)!==(d===3||d===7||d===1&&B===1))throw Error("wrong sign");
  }
  console.log(d, [1,7/4,2].map(B=>B*q/(B*(p+q)-Number(d===1))));
}
const D=[1,3,7,9], M=D.map(()=>D.map(()=>0)), c=D.map(()=>0);
let start=-1,last=-1;
for(let p=3;p<=N;p++) if(p!==5 && spf[p]===p){
  const i=D.indexOf(p%10); c[i]++;
  if(last<0)start=i; else M[last][i]++;
  last=i;
}
M[last][start]++;
const J=M.map((row,i)=>row.map((x,j)=>x-M[j][i]));
const a=[J[1][2],J[1][3],J[2][3]];
if(a.join()!=="747,2689,3376"||J.some(r=>r.reduce((x,y)=>x+y,0)))throw Error("flow replay");
const arc=(m,x,y)=>{if(x===y)return 0; if(x>y)return 1-arc(m,y,x);
  const b=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]].findIndex(([a,b])=>a===x&&b===y);
  return m>>b&1;};
for(let m=0;m<64;m++){
  if([0,1,2,3].every(x=>[0,1,2,3].every(y=>arc(m,x,y)===arc(m,(x+2)%4,(y+2)%4))))
    throw Error("a half-turn unexpectedly fixed a tournament");
}
function paths(v, left){
  if(!left.length)return 1;
  return left.reduce((s,w)=>s+(J[v][w]>0?paths(w,left.filter(x=>x!==w)):0),0);
}
const H=D.reduce((s,_,i)=>s+paths(i,[0,1,2,3].filter(k=>k!==i)),0);
if(H!==5)throw Error("wrong strong-four path count");
console.log({c,M,J,a,H});
