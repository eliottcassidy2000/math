// Node.js, exact 32-word decision-tree minimax. No query repetition.
function solve(e,target,rr=false){
const E=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);const seam=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){let A=E[i],B=E[j];if(A.some(x=>B.includes(x)))continue;let s=0;for(const a of A)for(const b of B)s|=1<<E.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b));seam.push(s)}
const pc=x=>{let k=0;while(x){x&=x-1;k++}return k};
let C=[...new Set(Array.from({length:1024},(_,a)=>seam.reduce((x,v,j)=>x|((pc(a&v)&1)<<j),0)))]; const W=seam.map((_,i)=>C.reduce((s,c,j)=>s|(((c>>i)&1)<<j),0));const T=target.map(i=>W[i]);
function ok(k){const seen=new Map();let nodes=0;function f(R,B,d){let cand=B.reduce((a,b)=>a|b,0);if(T.every(x=>!(cand&x)||!(cand&~x)))return true;if(!d||!R)return false;
const sig=R+'|'+B.join(',')+'|'+d;if(seen.has(sig))return seen.get(sig);nodes++;
const q=[];for(let i=0;i<15;i++)if(R>>i&1){let a=pc(cand&W[i]),b=pc(cand&~W[i]);q.push([i,Math.min(a,b)])}q.sort((a,b)=>b[1]-a[1]);
for(const [i] of q){let works=true; for(const mask of [W[i],~W[i]]){let L=B.map((x,j)=>(x&mask)|(j?(B[j-1]&~mask):0));if(!f(rr?R:R^(1<<i),L,d-1)){works=false;break}}if(works){seen.set(sig,true);return true}}
seen.set(sig,false);return false}
const B=[-1,...Array(e).fill(0)];return [f(32767,B,k),nodes]}
let result=[];for(let k=target.length;k<=15;k++){let r=ok(k);result.push([k,...r]);if(r[0])break}return result}
for (const target of [[0],[0,1],[0,3],[0,4],[0,6]]) for (const errors of [1,2]) console.log(JSON.stringify({target,errors,frontier:solve(errors,target).slice(-2)}));
