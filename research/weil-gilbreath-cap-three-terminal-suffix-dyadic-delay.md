# Cap-three terminal suffixes: exact short delay staircase and one-bit census

[Hardy's cap-two theorem](https://github.com/eliottcassidy2000/math/blob/b6f3e8276bff43cc9ca99ede51eda0dbbc18e6a7/research/hardy-gilbreath-terminal-only-cap-two-exact-suffix.md) recognizes terminal safety by the rightmost nonzero mark and gives sharp delay k−1. Cap three has a different delay profile. For an exit vector v in {0,1,2,3}^k, a bit b updates by `u_i=|u_(i-1)-v_i|` with incoming u before coordinate 1 equal to b. This cap is invariant under both transitions, so breadth-first search backwards from terminal values 2 and 3 is exact.

```
exit count k           1  2   3   4    5    6     7      8      9       10      11
safe exit vectors      2  5  15  59  218  909  3741  15255  60225  242638  976599
max shortest failure   0  1   3   3    7    7     7      7     15       15      15
```
For example `(3,0,3,0,3,0,3,1,1)` has nine exits and needs 15 bits before any unread suffix exposes a failure. The table fits `2^ceil(log2 k)-1`, unlike cap two; the table is **not** a proof of that formula at all lengths. Breadth-first search exhausts 4^11 states at its largest rung.

## A closed one-bit count for every length

There are exactly `(2*4^(k-1)+1)/3` k-vectors, k>=2, whose empty terminal value is binary but some one-bit suffix already fails. The two possible heights as b varies are consecutive before every coordinate, since absolute difference maps adjacent integers to adjacent integers. Write `a` for their lower value. Reading a v digit gives this three-state transducer:
```
a\v   0 1 2 3
 0    0 0 1 2
 1    1 0 0 1
 2    2 1 0 0
```
Starting with a=0, let N_i(n) count n-digit prefixes ending in a=i. The table gives `N_1(n+1)=4^n+N_1(n)`, and `N_2(n+1)=4^n−N_1(n)`. The empty exit is safe precisely when the last digit is 0 or 1. There are respectively 0, 1 and 2 such digits that cause a one-update terminal failure when a=0,1,2. So the required count is `N_1(k−1)+2N_2(k−1)=(2*4^(k-1)+1)/3`. At k=1 it is zero.

This is the same two-input interval mechanism as the [exact three-gap span fold](https://github.com/eliottcassidy2000/math/blob/a241a000e918b0e67c21a39ab70c14e59e5434a3/research/weil-gilbreath-three-gap-exact-span-and-two-guard-frontier.md), with a three-state rooted observer instead of independently chosen interval endpoints. The [span semiring](https://github.com/eliottcassidy2000/math/blob/1fa1a40a3e3bb40cba6d1f73f0ca3d90b2718046/research/shannon-gilbreath-exact-terminal-quotient-span-semiring.md) can use these exact terminal-state tests whenever a verified cut actually has cap three. It provides no such cutoff for primes on its own.

```js
const test=(base,k)=>{
 const N=base**k,head=new Int32Array(N).fill(-1),next=new Int32Array(2*N),d=new Int16Array(N).fill(-1),q=new Int32Array(N),u=new Int16Array(k);
 let at=0;
 for(let i=0;i<N;i++){
  let s=i;for(let j=k-1;j>=0;j--){u[j]=s%base;s=Math.floor(s/base);}
  if(u[k-1]>=2){d[i]=0;q[at++]=i;}
  for(let b=0;b<2;b++){let a=b,v=0;for(let j=0;j<k;j++){a=Math.abs(a-u[j]);v=base*v+a;}
   const e=2*i+b;next[e]=head[v];head[v]=e;}
 }
 for(let i=0;i<at;i++){const v=q[i];for(let e=head[v];e>=0;e=next[e]){const w=e>>1;if(d[w]<0){d[w]=d[v]+1;q[at++]=w;}}}
 const v=q[at-1];let s=v,w=[];for(let j=k-1;j>=0;j--){w[j]=s%base;s=Math.floor(s/base);}
 const count=N-at,max=d[v],hist=Array(max+1).fill(0);
 for(const x of d)if(x>=0)hist[x]++;
 return {k,count,max,w,hist};
};
const R=Array.from({length:11},(_,i)=>test(4,i+1));
if(R.map(x=>x.count).join()!=="2,5,15,59,218,909,3741,15255,60225,242638,976599"||
 R.map(x=>x.max).join()!=="0,1,3,3,7,7,7,7,15,15,15"||
 R.slice(1).some(r=>r.hist[1] !== (2*4**(r.k-1)+1)/3))throw Error("cap-three replay");
console.log(R);
```
