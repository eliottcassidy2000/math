# Modulus five: exact feedback reads for two and three wrong reports

The [fixed-bank budget](https://github.com/eliottcassidy2000/math/blob/7ed41df3e99c9b083d877fa4a59a2520ce39ae23/research/heraclitus-gilbreath-mod-five-four-mask-all-fault-budgets.md) for four guarded mask bits modulo five is ceil(5(2t+1)/3) with t arbitrary wrong symbols and no erasures. With adaptive guarded reports the exact worst-case costs for t=1,2,3 are **5,7,10**, compared with **5,9,12** fixed. The t=1 comparison agrees with [Euler's analysis](https://github.com/eliottcassidy2000/abstract-structures/blob/c80b12b6a7ee8e70289ac230e46649bd02026eb0/research/gilbreath-four-mask-adaptive-modulus-thresholds.md). At t=2 an optimal tree starts at address 7 with guard mask 3; at t=3 one starts at address 1 with guard mask 1.

Keep disjoint candidate sets A_i by number i of mismatches. On reply y in fiber M, the next A_i is (A_i∩M) ∪ (A_(i−1)\M), dropping higher mismatch states. A tree wins exactly when some allowed row takes every possible reply to a winning tree. Row partitions may be deduplicated, but even a symbol in an empty fiber is a possible wrong reply.

Two exact prunes make the replay small. Each candidate with b faults left produces exactly sum_(j<=b) binom(d,j)4^j distinct answer transcripts in d steps; to decode, these sets must be disjoint over candidates. Separately, if the remaining fault budgets of two candidates sum to at least d, the adversary can keep both alive: when their truthful symbols differ, spend one unit from a candidate with a nonempty budget while returning the other's symbol. So the sum of the two largest remaining budgets must be strictly smaller than d.

## A uniform lower bound from clean transcripts

For every t>=1, at least **2t+3** queries are required in this palette. Suppose 2t+2 sufficed. Follow the first three truthful replies from any mask. If a rival disagreed with at most one of those replies, then the remaining budgets of the pair sum to at least 2t−1, as many as the remaining reads. Thus the first three truthful replies would have to certify the true mask even against all rivals with one mismatch. The finite test below rules that out for the palette, while verifying that four suffice for this clean-transcript task. The uniform bound is sharp at t=1,2, but t=3 proves that it is not always sharp. No formula for larger t is claimed.

```js
const q=5,U=65535,R=new Map();
const pc=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
for(let s=0;s<16;s++)for(let G=0;G<16;G++){
 const a=Array(q).fill(0);
 for(let x=0;x<16;x++){let y=1;for(let j=0;j<4;j++)
   if((G&x)>>j&1)y=y*Math.max(1,s+1-4*j)%q;a[y]|=1<<x;}
 const z=a.filter(Boolean).sort((a,b)=>a-b).join(",");
 if(!R.has(z))R.set(z,{s,G,a});
}
const rows=[...R.values()];
const next=(A,m)=>A.map((a,j)=>(a&m)|(j?A[j-1]&~m:0));
function clean(A,B,d){
 if(!A||(pc(A)===1&&!B))return true;
 return d>0&&rows.some(r=>r.a.every(m=>clean(...next([A,B],m),d-1)));
}
function audit(t,dMax){
 const mem=new Map(),V=Array.from({length:dMax+1},(_,d)=>
  Array.from({length:t+1},(_,b)=>{let z=1,v=1;
   for(let j=1;j<=Math.min(b,d);j++){v=v*(d-j+1)*4/j;z+=v;}return z;}));
 function rec(A,d){
  const c=A.map(pc);
  if(c.reduce((a,b)=>a+b,0)<=1)return true;
  if(!d)return false;
  const B=[];
  for(let i=0;i<=t&&B.length<2;i++)
   for(let j=0;j<c[i]&&B.length<2;j++)B.push(t-i);
  if(B[0]+B[1]>=d||c.reduce((v,x,i)=>v+x*V[d][t-i],0)>5**d)return false;
  const k=d+":"+A.join(",");
  if(mem.has(k))return mem.get(k);
  const ans=rows.find(r=>r.a.every(m=>rec(next(A,m),d-1)))||false;
  mem.set(k,ans);return ans;
 }
 const initial=[U,...Array(t).fill(0)];
 return [rec(initial,dMax-1),rec(initial,dMax)];
}
if(clean(U,0,3)||!clean(U,0,4))throw Error("clean depth");
for(const [t,n] of [[1,5],[2,7],[3,10]]){
 const [lo,hi]=audit(t,n);
 if(lo||!hi)throw Error("budget "+t);
 console.log(t,n,[hi.s,hi.G]);
}

```

This is about an abstract guarded observation bank, not the occurrence of prime configurations or control of the Gilbreath wall.
