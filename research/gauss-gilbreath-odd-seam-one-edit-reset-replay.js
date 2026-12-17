function search(m,mode,limit=1200000){
 const S=(1<<m)-1,maps=[0,1].map(b=>Array.from({length:S+1},(_,x)=>{
  let y=0;for(let i=0;i<m;i++)if(x>>i&1)y|=1<<((i+Number((i%2)===b))%m);return y;}));
 const one=x=>!(x&(x-1));
 function clip(a,s){a=[...new Set(a)].filter(x=>!one(x)&&(x&s)!==x);return a.filter(x=>!a.some(y=>y!==x&&(x&y)===x)).sort((x,y)=>x-y);}
 let D=new Map([[""+S,[S,[],"",1n]]]),seen=new Set(D.keys());
 for(let n=0;D.size;n++){
  let N=new Map();let best="", count=0n;
  for(const [s,a,w,h] of D.values())if(one(s)&&!a.length){best=w;count+=h;}
  if(count)return {m,mode,n,w:best,count:String(count),seen:seen.size};
  for(const [s,a,w,h] of D.values())for(let b=0;b<=1;b++){
   const t=maps[b][s], c=clip([...a.map(x=>maps[b][x]),...(mode==="both"?[s,maps[1-b][s]]:mode==="delete"?[s]:[maps[1-b][s]])],t), key=[t,...c].join(",");
   if(N.has(key))N.get(key)[3]+=h;
   else if(!seen.has(key))N.set(key,[t,c,w+b,h]);
  }
  for(const k of N.keys())seen.add(k);if(seen.size>limit)return {m,mode,n:n+1,seen:seen.size,front:N.size};
  D=N;
 }
}
for(const mode of ["flip","delete","both"])for(let m=3;m<=9;m+=2)console.log(search(m,mode));
function candidate(m){
 const k=(m-1)/2,A="10".repeat(k-1)+"100",D="100"+"10".repeat(k-2)+"100";
 return "00"+A+D.repeat(k-2)+"100"+A;
}
function verify(m,W){
 const step=(s,b)=>(s+Number(s%2===+b))%m;
 const states=Array.from({length:m},(_,i)=>i), P=[states], Q=[...W,0].map(()=>[]);
 Q[W.length]=states;
 for(let i=0;i<W.length;i++)P.push([...new Set(P[i].map(s=>step(s,W[i])))]);
 for(let i=W.length-1;i>=0;i--)Q[i]=states.map(s=>Q[i+1][step(s,W[i])]);
 if(P[W.length].length!==1)return false;
 for(let i=0;i<W.length;i++)for(const del of [true,false]){
  const v=P[i].map(s=>Q[i+1][del?s:step(s,1-+W[i])]);
  if(v.some(x=>x!==v[0]))return false;
 }
 return true;
}
let edits=0;
for(let m=7;m<=101;m+=2){
 const w=candidate(m);if(!verify(m,w))throw Error("candidate "+m);edits+=2*w.length;
}
console.log({edits,lastLength:candidate(101).length});
const x=search(11,"flip");if(x.n!==63||x.count!=="1"||x.w!==candidate(11))throw Error("order eleven");console.log(x);