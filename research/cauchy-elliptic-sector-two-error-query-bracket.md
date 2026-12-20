# Two wrong reads: the exact elliptic 60-word sector budget

The [exact one-error budget](https://github.com/eliottcassidy2000/math/blob/1efa25b3c307a77d623b27e75641421986e2a4f5/research/cauchy-elliptic-interval-one-wrong-read-budget.md) and the [two-deadline product replay](https://github.com/eliottcassidy2000/math/blob/b881086c08a674caf08745b6e3805b619fca5291/research/shannon-elliptic-one-lie-simultaneous-clean-and-dirty-budget.md) motivate asking for two wrong answers. For either of the signed-isometric 60-word interval/corner sectors, with named bits allowed to be reread, the fixed budget is **100**, and the adaptive budget is exactly **17**. The full recursion excludes depth 16; the restricted search is used only for the upper bound.

At each coordinate a pair differs there alone, so the fixed scheme needs five reads of each coordinate for distance five; majority on each coordinate suffices. For adaptive reads keep three disjoint candidate sets recording zero, one, or two mismatches. Update matching candidates in place and move a nonmatching candidate one layer higher. The transcript bound for d remaining reads is |A|(1+d+binom(d,2))+|B|(1+d)+|C|≤2^d, by counting answer paths. Rotation fixes the initial query, and global complement makes its two answers equivalent. No later query is fixed. When a branch returns the identical state it can be omitted: if a query with such a branch wins, the same state was winnable with one fewer read and that subtree can be run directly.

With all eligible queries available, depth 16 is impossible (501,411 memoized states). To show depth 17 suffices, sort eligible queries by the larger branch transcript weight and try only the first four; *success* certifies a valid strategy because both answer branches are still checked. Failure in this restricted version is not a lower bound. When only two distinct candidates remain, the exact two-candidate budget is one plus their total remaining lie allowances: repeatedly read a coordinate on which they differ. For necessity the adversary can keep both candidates viable for that many reads minus one by charging each answer to the candidate whose bit it contradicts, while any equal bit wastes a query.

```js
const W=[];
for(let s=0;s<20;s++) for(let l=9;l<=11;l++){
  let w=0;for(let j=0;j<l;j++)w|=1<<((s+j)%20);W.push(w);
}
const F=(1n<<60n)-1n;
const S=Array.from({length:20},(_,i)=>W.reduce((m,w,k)=>
  m|((w>>i)&1?1n<<BigInt(k):0n),0n));
function pc32(x){
 x=x-((x>>>1)&0x55555555);
 x=(x&0x33333333)+((x>>>2)&0x33333333);
 return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;
}
function pc(x){return pc32(Number(x&0xffffffffn))+pc32(Number(x>>32n));}
function weight(a,b,c,d){
  return (1+d+d*(d-1)/2)*pc(a)+(d+1)*pc(b)+pc(c);
}
function check(D,limit){
 const memo=new Map();
 function win(a,b,c,d,root=false){
  const u=a|b|c,v=u&(u-1n);
  if(!v)return true;
  if(!d||weight(a,b,c,d)>2**d)return false;
  if(!(v&(v-1n)))return d>=1+2*pc(a)+pc(b);
  const key=a|(b<<60n)|(c<<120n)|(BigInt(d)<<180n);
  if(memo.has(key))return memo.get(key);
  const qs=[];
  for(let i=0;i<(root?1:20);i++){
   const s=S[i],A=a&s,B=b&s,C=c&s;
   const x=[a^A,(b^B)|A,(c^C)|B,d-1],y=[A,B|(a^A),C|(b^B),d-1];
   if((x[0]===a&&x[1]===b&&x[2]===c)||
      (y[0]===a&&y[1]===b&&y[2]===c))continue;
   const r0=weight(...x),r1=weight(...y);
   if(Math.max(r0,r1)<=2**(d-1))qs.push(r0>=r1?[r0,x,y]:[r1,y,x]);
  }
  qs.sort((x,y)=>x[0]-y[0]);
  for(const [,x,y] of qs.slice(0,limit))if(win(...x)&&win(...y)){
    memo.set(key,true);return true;
  }
  memo.set(key,false);return false;
 }
 // First read coordinate zero and receive answer zero, by symmetry.
 return win(F^S[0],S[0],0n,D-1,false);
}
if(check(16,20)||!check(17,4))throw Error("budget certificate failed");
```

The [marked-noise atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) distinction now has three live layers. The signed coordinate change preserves all three layers because it only renames questions and flips known answers; no transport of the marked elliptic doubling/tripling actions is assumed.
