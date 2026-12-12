// Exact tree-cut fiber check, with all rooted labelled trees through five vertices.
function* permutations(x,k=0){if(k===x.length){yield x.slice();return}for(let i=k;i<x.length;i++){[x[k],x[i]]=[x[i],x[k]];yield* permutations(x,k+1);[x[k],x[i]]=[x[i],x[k]];}}
function* trees(n){
 const a=Array(n-2).fill(0);
 for(let code=0;code<n**(n-2);code++){
  let q=code;for(let i=0;i<a.length;i++){a[i]=q%n;q=Math.floor(q/n);}
  const d=Array(n).fill(1),edges=[];
  for(const x of a)d[x]++;
  for(const x of a){const y=d.indexOf(1);d[y]=0;d[x]--;edges.push([y,x]);}
  edges.push(d.map((v,i)=>v?i:-1).filter(i=>i!==-1));yield edges;
 }
}
const pop=n=>{let t=0;for(;n;n&=n-1)t++;return t;};
let treeCount=0,cases=0,fibers=0;
function check(n,edges,doAll){
 const pad=(1<<n)-1, I=Array.from({length:n},(_,i)=>i),D=I.map(()=>[]);
 for(const [a,b] of edges){D[a].push(b);D[b].push(a);}
 const order=[0],parent=[-1];
 for(const a of order)for(const b of D[a])if(b!==parent[a]){parent[b]=a;order.push(b);}
 const sub=I.map(i=>1<<i);
 for(const a of order.slice(1).reverse())sub[parent[a]]|=sub[a];
 const K=I.map(i=>pad^sub[i]), data=[];
 for(const r of permutations(I.slice())){
  const pk=K.map(mask=>I.reduce((a,i)=>mask>>i&1?a|(1<<r[i]):a,0));
  const C=I.slice(1).flatMap(a=>I.slice(1).map(b=>pop(pk[a]&K[b])));
  data.push({r,C});
 }
 const modes=doAll?Array.from({length:1<<(n-1)},(_,i)=>i<<1):[pad-1,(pad-1)&0b10101010,(pad-1)&0b01010100];
 for(const mask of modes)for(const mod of [0,2,3]){
  const counts=new Map(),checks=new Map(), memo=new Map();
  function match(s){
   if(!s)return 1;if(memo.has(s))return memo.get(s);
   const i=31-Math.clz32(s&-s),rest=s^(1<<i);let out=match(rest);
   for(const j of D[i]){
    const e=parent[j]===i?j:i;
    if((mask>>e&1)&&(rest>>j&1))out+=match(rest^(1<<j));
   }
   memo.set(s,out);return out;
  }
  for(const {r,C} of data){
   const end=r.reduce((v,b,i)=>{
    if(i===b)return v|(1<<i);
    if(r[b]===i&&(parent[i]===b||parent[b]===i)){
     const e=parent[i]===b?i:b;
     if(mask>>e&1)return v|(1<<i);
    }
    return v;
   },0);
   const key=C.filter((_,j)=>j%(n-1)!==Math.floor(j/(n-1))||!(mask>>(j%(n-1)+1)&1)).map(v=>mod?v%mod:v).join(",");
   const want=match(end);
   if(checks.has(key)&&checks.get(key)!==want)throw Error("predictions disagree");
   checks.set(key,want);counts.set(key,(counts.get(key)||0)+1);cases++;
  }
  for(const [k,size] of counts)if(size!==checks.get(k))throw Error(JSON.stringify({n,edges,mask,mod,size,prediction:checks.get(k)}));
  fibers+=counts.size;
 }
 treeCount++;
}
for(let n=2;n<=5;n++)for(const e of trees(n))check(n,e,n<=4);
for(const n of [6,7]){
  check(n,Array.from({length:n-1},(_,i)=>[i,i+1]),false);
  check(n,Array.from({length:n-1},(_,i)=>[0,i+1]),false);
}
check(7,[[0,1],[0,2],[1,3],[1,4],[2,5],[2,6]],false);
console.log({treeCount,cases,fibers});
