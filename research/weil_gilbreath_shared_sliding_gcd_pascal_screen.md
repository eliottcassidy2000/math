# Share the Gilbreath gcd screen without sharing its gcd

[Cauchy's input-side screen](https://github.com/eliottcassidy2000/math/blob/64afcf6de6e1a911e3587974b8648ec77745e35b/research/gilbreath_penultimate_rail_gcd_pascal_prime_half_gap_screen.md) keeps the gcd of each parent block separately. It is possible to share the Pascal work across every adjacent gate at one fixed depth without relaxing any of those gcds.

Let z be a nonnegative integer row of length N, e.g. the first absolute difference of the prime half-gaps. Fix n<N. For each length n+1 window starting i let g_i,H_i be its gcd and max. With shift S and bitwise XOR, form the packed word array
```
w_i = lowbit(z_i), with lowbit(0)=0
T = product over set bits b of n of (I XOR S^(2^b)) applied to w.
```
Then the parity of the nth difference on window i after normalizing by g_i is the bit at lowbit(g_i) of T_i, that is, the indicator of a nonzero intersection of those two bit masks. All-zero windows are handled separately.

**Why it works.** Every entry in window i is divisible by g_i. For nonzero z, its quotient z/g_i is odd exactly when its 2-adic valuation equals that of g_i. lowbit(z) encodes that valuation as a single bit. Over F₂, signs disappear from each absolute fold. Thus the separate normalized parities are precisely the locally selected coordinates of the packed Pascal convolution. This uses [the Rule 90 pulse dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/prime-residue-or-pascal-pulse.md), but does not assume that the array has one common nonzero height.

In particular g_i=2,3,p² or 0 causes no difficulty; the odd part of g_i still matters for the integer bounds. A global gcd replacement is not equivalent. For example in z=(0,2,1) and n=1 the first window has gcd 2 and gives normalized parity 1, but undoing only the global gcd leaves parity 0 there. [Marked staircase survival](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) similarly keeps the mark after the positional composition; [Project 11's named Frobenius slots](https://github.com/eliottcassidy2000/absolute-shtuka/blob/eb1f8bcd43f2b8338f2c8763b05dfe74c691f416/notes/project11-consecutive-frobenius-descent-threshold-20261215.md) give a different illustration of why a common readout need not mean a common scale. No cross-prime descent is inferred.

Compute g_i,H_i using two running aggregate stacks for the fixed sliding window. Each sample is pushed, transferred, and popped at most once. The batch costs O(N) gcd/max operations and O(N popcount(n)) packed XOR word operations, with O(N+n) space including all answers. Width is the bit length of max z, so for arbitrary-precision input the word costs must also be counted. For dyadic n there is one XOR pass. The output matches the locally restarted screen exactly and imposes no additional sign condition.

**Tie convention for the prefix companion.** When the ending input f is positive, the first move with left input A_j≥R_(j−1)>0, allowing positive ties, is exactly the first j with the inward prefix sum ≥f. Before that first crossing R_(j−1)=f−sum_{i<j}A_i>0. To veto even a positive tie, use a strict upper-bound comparison with f. At the [127 example](https://github.com/eliottcassidy2000/math/blob/f5a7cc9e30b65cbe12509255fdfe1c44d8728c34/research/weil_gilbreath_actual_penultimate_rail_prefix_budget.md), the four residual parity bits are 0,1,1,1 and cap 1; hence the rounded upper bound is 3+3=6<7. This tests the actual absolute difference, not the set of positive moves in a pinned-wall mixed lift.

Replay below compares 259,684 actual windows (first folded half-gaps, primes ≤300,000) and 146,944 integer test windows to the per-window formula. It is a check of algebra and the batch implementation, not a claim that many prime orientations are decided.

```js
const gcd=(a,b)=>{while(b){[a,b]=[b,a%b];}return a;};
const lo=x=>x&-x;
function batch(z,n){
  let t=z.map(lo);
  for(let h=1;h<=n;h*=2) if(n&h) {
    for(let i=0;i<t.length-h;i++) t[i]^=t[i+h];
    t.length-=h;
  }
  const L=[],R=[],out=[];
  function push(S,x){const a=S.at(-1);S.push([x,gcd(a?.[1]??0,x), Math.max(a?.[2]??0,x)]);}
  function pop(){if(!L.length)while(R.length)push(L,R.pop()[0]);L.pop();}
  for(let j=0;j<z.length;j++){
    push(R,z[j]);
    if(j<n)continue;
    const a=L.at(-1),b=R.at(-1),g=gcd(a?.[1]??0,b?.[1]??0),H=Math.max(a?.[2]??0,b?.[2]??0);
    const e=(t[j-n]&lo(g))!==0?1:0;
    out.push([g,H,e]);
    pop();
  }
  return out;
}
function naive(z,n,i){
  let g=0,H=0,b=0;
  for(let k=0;k<=n;k++){g=gcd(g,z[i+k]);H=Math.max(H,z[i+k]);}
  if(g)for(let k=n;;k=(k-1)&n){b^=(z[i+k]/g)&1;if(k===0)break;}
  return [g,H,b];
}
let counts=[0,0];
function check(z,ns,idx){
 for(const n of ns){
  const B=batch(z,n);
  if(B.length!==z.length-n)throw Error('length');
  for(let i=0;i<B.length;i++){
   if(B[i].join()!=naive(z,n,i).join())throw Error('screen');
   counts[idx]++;
  }
 }
}
const N=300000,s=new Uint8Array(N+1),p=[];
for(let i=2;i<=N;i++)if(!s[i]){p.push(i);for(let j=i*i;j<=N;j+=i)s[j]=1;}
const h=p.slice(2).map((x,i)=>(x-p[i+1])/2);
check(h.slice(1).map((x,i)=>Math.abs(x-h[i])),[0,1,2,3,6,10,14,30,63,127],0);
let state=717;
for(let k=0;k<256;k++){
 const v=Array.from({length:100},()=>{state=(Math.imul(1664525,state)+1013904223)>>>0;return ((state>>>24)%15)<<((state>>>19)%11);});
 check(v.map((x,i)=> i<k%40?x*32:x),[0,1,5,9,17,31,63],1);
}
console.log(counts);
```
