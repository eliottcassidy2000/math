const D=require('./gilbreath-two-step-parity-deficits-67.json');
const Q=require('./gilbreath-two-step-mark-lower-core-23.json');
const maxW=209,R=new Map(D.map(x=>[x.j,x.d])),pc=x=>x&1;
const match=(a,k)=>{let x=0,y=0;for(let i=a.length-1;i>=k;i--)[x,y]=[Math.max(x,a[i]+y),x];return x};
function lower(d,S){let b=d.map(x=>x&1);for(let [i,T] of S)if(i<d.length&&d[i]>=T)b[i]=Math.max(b[i],T+((d[i]-T)&1));return b;}
const checks=Q.map(q=>{
 const d=R.get(q.j),b=lower(d,q.selected);
 if(q.target-match(b,q.k)!==q.rhs)throw Error("bad residual");
 return {d,b,k:q.k,rhs:q.rhs};
});
const max=Array.from({length:maxW},(_,i)=>Math.max(0,...D.map(r=>r.d[i]||0)));
const full=[];
for(let i=0;i<maxW;i++)for(let T=2;T<=max[i];T++){
 const col=checks.map(({d,b,k})=>i>=k&&i<d.length&&d[i]>=T?Math.max(0,T+((d[i]-T)&1)-b[i]):0);
 full.push(col);
}
const uniq=[...new Map(full.map(x=>[x.join(","),x])).values()];
const A=uniq.filter(x=>!uniq.some(y=>y!==x&&y.every((v,j)=>v>=x[j])&&y.some((v,j)=>v>x[j])));
const rhs=checks.map(x=>x.rhs),n=A.length,m=rhs.length;
if(full.length!==4633||uniq.length!==410||n!==70)throw Error("core census");
let sup=Array.from({length:m},(_,j)=>A.map((a,i)=>a[j]?i:-1).filter(i=>i>=0)),maxG=rhs.map((_,j)=>Math.max(...A.map(a=>a[j]))),mask=sup.map(s=>s.reduce((x,i)=>x|1n<<BigInt(i),0n)),memo=new Set,nodes=0;
function can(R,k){
 nodes++;if(R.every(x=>x===0))return true;if(k===0)return false;
 let key=k+"|"+R.join(",");if(memo.has(key))return false;
 let cs=R.map((v,j)=>({j,v,need:Math.ceil(v/maxG[j]),n:sup[j].length})).filter(x=>x.v>0);
 if(cs.some(x=>x.need>k))return false;
 let pack=0,used=0n;for(let x of cs.slice().sort((a,b)=>a.n/a.need-b.n/b.need))if(!(used&mask[x.j])){used|=mask[x.j];pack+=x.need}if(pack>k)return false;
 cs.sort((a,b)=>a.n/a.need-b.n/b.need);let j=cs[0].j;
 let next=sup[j].map(i=>R.map((x,l)=>Math.max(0,x-A[i][l])));
 next=next.filter(x=>!next.some(y=>y!==x&&y.every((v,l)=>v<=x[l])&&y.some((v,l)=>v<x[l])));
 next.sort((a,b)=>a.reduce((s,x)=>s+x,0)-b.reduce((s,x)=>s+x,0));
 for(let r of next)if(can(r,k-1))return true;memo.add(key);return false;
}
if(can(rhs,9))throw Error("lower bound failed");
const S=[[0,3],[1,5],[2,2],[4,2],[6,8],[13,2],[21,9],[23,2],[38,3],[39,9]];
for(let r of D){let b=lower(r.d,S);for(let [k,t] of r.bad)if(match(b,k)<t)throw Error("upper failed");}
console.log({full:full.length,unique:uniq.length,nondominated:n,nodes,marks:S.length});
