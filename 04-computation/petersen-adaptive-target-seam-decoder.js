
function solve(target,e,s,maxDepth,report){
 const pairs=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)pairs.push([a,b]);const wordMasks=[];
 for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){const [a,b]=pairs[i],[c,d]=pairs[j];if(new Set([a,b,c,d]).size!==4)continue;let m=0;for(const u of [a,b])for(const v of [c,d])m|=1<<pairs.findIndex(([x,y])=>x===Math.min(u,v)&&y===Math.max(u,v));wordMasks.push(m);}
 function pc(x){let y=0;while(x){x&=x-1;y++;}return y}
 const words=[...new Set(Array.from({length:1024},(_,x)=>wordMasks.reduce((a,m,i)=>a|((pc(x&m)&1)<<i),0)))].sort((a,b)=>a-b);
 const Y=wordMasks.map((_,j)=>words.reduce((m,w,k)=>m|(((w>>j)&1)<<k),0));
 const tMask=target.reduce((m,i)=>m|(1<<i),0);
 const groups=[...new Set(words.map(w=>w&tMask))].map(z=>words.reduce((m,w,k)=>m|(((w&tMask)===z?1:0)<<k),0));
 const low=k=>31-Math.clz32(k&-k);
 const memo=new Map();let visits=0;
 function can(U,A,l,k){
   let X=A.reduce((u,x)=>u|x,0);
   if(groups.some(g=>!(X&~g)))return true;
   if(k===0)return false;
   let state=[U,l,k,...A].join(',');if(memo.has(state))return memo.get(state);
   // Every distinct target pair must be separable even if all future queries
   // answer adversarially on the differences between these two words.
   for(let i=0;i<A.length;i++)for(let B=A[i];B;B&=B-1){
     let b=low(B);let forbidden=groups.find(g=>g&(1<<b));
     for(let j=i;j<A.length;j++)for(let C=A[j]&~forbidden;C;C&=C-1){
       let c=low(C), need=2*e-i-j+l+1;
       if(k<need || pc((words[b]^words[c])&U)<need){memo.set(state,false);return false;}
     }
   }
   visits++;
   let opts=[];
   for(let B=U;B;B&=B-1){
     const j=low(B), V=U^(1<<j);
     const p=A.map((w,i)=>(w&Y[j])|((A[i-1]??0)&~Y[j]));
     const q=A.map((w,i)=>(w&~Y[j])|((A[i-1]??0)&Y[j]));
     opts.push([V,p,q,Math.max(pc(p[0]),pc(q[0]))]);
   }
   opts.sort((a,b)=>a[3]-b[3]);
   for(const [V,p,q] of opts) if(can(V,p,l,k-1)&&can(V,q,l,k-1)&&(!l||can(V,A,l-1,k-1))){memo.set(state,true);return true;}
   memo.set(state,false);return false;
 }
 let logs=[];
 for(let k=0;k<=maxDepth;k++){let hit=can(32767,[-1,...Array(e).fill(0)],s,k);logs.push([k,hit,visits,memo.size]);if(hit)break}
 return logs;
}

const assert = require("node:assert/strict");
const budgets = [[0,0],[0,1],[1,0],[1,1],[2,0]];
const cases = [
  [[0], [1,3,5,7,10]], [[0,1], [2,3,7,8,11]],
  [[0,3], [2,3,7,8,11]], [[0,4], [2,4,7,8,11]],
];
for (const [target, expected] of cases) {
  const actual = budgets.map(([e,s]) => {
    const log = solve(target,e,s,15);
    assert.equal(log.at(-1)[1],true);
    return log.at(-1)[0];
  });
  assert.deepEqual(actual,expected);
  console.log(target.join(","),actual.join(" "));
}
