# The sparse K4 border keeps its adaptive advantage under erasures

Use exactly [Euler's 193 legal physical probes](https://github.com/eliottcassidy2000/math/blob/6ff370b0285bd5bd3bfaabbe3f354adf4620346f/research/euler-k4-strong-border-six-adaptive-reads.md), with the same nine-vertex strong wrapper and second bit of the Hamilton-path count. An erasure reports no bit, the reader learns which query was erased, and an erased probe still counts as used. **No physical probe may be reread.** We ask to identify the labeled four-vertex core, not just one scalar property of it.

For every e=0,...,9, the optimal worst-case adaptive cost with at most e erasures is **6+e**. [Littlewood's no-six-fixed result](https://github.com/eliottcassidy2000/math/blob/4becf5bf430f2ba14d88a871d007afa57d92ee12/research/littlewood-chan-pak-k4-fixed-seven-adaptive-six.md) gives a fixed lower bound of **7+e**: erase a predetermined e positions, leaving at most six fixed probes in a shorter bank. This does not identify the fixed optimum for e>=1.

For the adaptive lower bound, erase the first e attempts. No information has arrived and the 64 possible cores still require at least six ordinary binary reports. For the upper bound, insist on exact halves each time a bit arrives. At a node remember (S,F,e'), the set S of compatible cores, the physical probes F already erased, and the budget e' left. A previously successful probe is constant on S and can never split it again, so we need not record it. A legal balanced q outside F is a certificate precisely when both halves have certificates at the same e' and, if e' is positive, the unshrunk set has a certificate after adding q to F and consuming one erasure. This recursion decreases log_2(|S|)+e' on every branch. A certificate therefore uses exactly six successful bits without rereading anything, even if all e erasures are adversarial.

The replay below starts with a single generator for the physical truth tables and verifies **every reachable branch** of the found policy, including the erasures. The nine-erasure policy uses 198,912 verified nonterminal states. For one erasure, the first physical mask is 2056; if erased, 3160 is the next probe. A separate direct replay over all 64 cores and each possible single-erasure position gives seven attempts in the worst case, with no repeats.

Some fixed upper bounds for comparison: 12 distinct probes suffice for one erasure; 15 suffice for two; 21 suffice for four; and 36 suffice for nine. These upper examples are not claimed optimal. Verification simply checks the required distance between every pair of 64 transcripts.

```js
// First run the `make(n)` function from Euler's replay linked above.
const A=new Map(make(4));
if(A.size!==193)throw Error("physical bank");
const solve=(A,E)=>{
 const probes=[...A.keys()].sort((a,b)=>{const p=[2056,3160,264,920,35];let i=p.indexOf(a),j=p.indexOf(b);return (i<0?10000+a:i)-(j<0?10000+b:j);});
 const full=(1n<<64n)-1n,memo=new Map(),wt=x=>{let d=0;for(;x;x&=x-1n)d++;return d;};
 const key=(S,F,e)=>S+":"+e+":"+F.join(",");
 function fit(S,F,e){
  if((S&(S-1n))===0n)return true;
  const k=key(S,F,e);if(memo.has(k))return memo.get(k)!==null;
  const d=wt(S)/2;
  for(let q of probes)if(!F.includes(q)){
   let L=S&A.get(q);if(wt(L)!==d)continue;
   if(fit(L,F,e)&&fit(S^L,F,e)&&(!e||fit(S,[...F,q].sort((a,b)=>a-b),e-1))){memo.set(k,q);return true;}
  }memo.set(k,null);return false;
 }
 if(!fit(full,[],E))return {E,ok:false,memo:memo.size};
 let checked=new Set();
 function check(S,F,e){
   if((S&(S-1n))===0n)return;
   const k=key(S,F,e);if(checked.has(k))return;checked.add(k);
   const q=memo.get(k);if(q==null||F.includes(q))throw Error("missing/repeat");
   const L=S&A.get(q);if(wt(L)*2!==wt(S))throw Error("not balanced");
   check(L,F,e);check(S^L,F,e);if(e)check(S,[...F,q].sort((a,b)=>a-b),e-1);
 }
 check(full,[],E);const total=checked.size;
 return {E,ok:true,memo:memo.size,root:memo.get(key(full,[],E)),total};
};
const rs=Array.from({length:10},(_,e)=>solve(A,e));
if(!rs.every(z=>z.ok)||rs[9].total!==198912)throw Error("policy");
console.log(rs);
const banks={"2":[256,384,2056,400,2128,1152,897,3,1049,563,3137,3265],"3":[3088,18,66,904,386,3138,3201,384,3200,97,34,898,3097,1153,401],"5":[3083,2240,2136,563,3201,1153,3138,97,515,113,536,3272,128,1104,3139,1049,1217,129,193,401,8],"10":[409,129,136,920,3160,656,387,2120,81,98,664,2128,114,2241,3072,770,904,192,3144,1033,24,3096,771,563,67,35,2114,11,395,2051,386,113,3075,1091,0,531]};
for(const [d,Q] of Object.entries(banks)){
 if(new Set(Q).size!==Q.length||Q.some(q=>!A.has(q)))throw Error("bank");
 for(let x=0;x<64;x++)for(let y=0;y<x;y++){
   let count=0;
   for(const q of Q)count+=Number(((A.get(q)>>BigInt(x))^(A.get(q)>>BigInt(y)))&1n);
   if(count<Number(d))throw Error([d,x,y]);
 }
}
```
