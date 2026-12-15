# Count and locate wheel-clean holes in a compressed Gilbreath basin

The [deficit reflection rule](https://github.com/eliottcassidy2000/math/blob/7b67f70b3e2a27f44e74a7565c8dd2e6bf4dbf882/research/gilbreath-deficit-reflection-and-first-hole.md) and [bounded reflection register](https://github.com/eliottcassidy2000/math/blob/1f2d825a1b034113f7f0054d0f79344796e3f056/research/gilbreath-hole-ledger-bounded-reflection-register.md) track the actual positions of holes. The next test is to distinguish holes that the small-prime wheel already rejects from holes the wheel lets through. This follows the archive's [local update versus global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md) distinction: the reflected suffix is a cheap update, but the candidate label needs a named residue read.

For a prefix with apex 1, use half-gap units. Let B be the largest accepted half-gap and let S be the 0–1 word indexed by deficit d=B−x, with 1 meaning that half-gap x is accepted. Initially B=1 and S contains two ones, for inputs {0,1} into the final odd fold. On undoing a fold of center a, take the old word, append the reversal of old deficits B−min(a,B) through B−1 inclusive, then append max(0,a−B) zeros. The new maximum is B+a. The two inverse branches are a+y and a−y (with y≤a), giving the old deficit d and the reflected deficit 2B−d respectively. The duplicate y=0 is counted once.

## Exact modular statistics

Fix an odd wheel modulus W. Store for each grammar node a histogram H of its accepted indices d modulo W, and Hminus for the same word excluding its last index. To count accepted positions in the first t bits of a node, either recurse entirely into the old word or add the whole old histogram and one reflected histogram difference. Specifically if the prefix has already used the old word and u bits of its appended reversal, that added histogram is
```
reflect_(2B) (Hminus_old − prefix_old(B−u)),
reflect_c: residue r -> c−r mod W.
```
Trailing zeros add nothing. In particular a prefix query has only **one** recursive branch. Build k folds with O(k²W) integer operations and O(kW) stored entries, then answer any interval histogram in O(kW) operations. Integer counts use only O(log(B+1)) bits. This complexity does not require expanding the bit word, even when a fold creates a trillion zeros.

If the current label is q, a deficit residue r is wheel-clean exactly when gcd(q+2(B−r),W)=1. For a requested half-gap interval use the corresponding reversed deficit interval, then subtract its accepted histogram from the histogram of *all* indices in that interval. This counts wheel-clean positive holes, not merely holes whose gap itself is a unit. Binary search on prefix counts selects the i-th wheel-clean rejected gap in O(kW log(B+1)) operations. The translation by 2B in the reflection and the translation by q+2B in the wheel test must both remain marked.

## Exact example

Omit 23 and 41 from the prime prefix through 43. The admissible full-gap basin is {2,6,10,14,18,20,22}. The wheel {3,5,7} permits 4,10,16,18 below the ceiling. The compressed test finds:
- accepted wheel-clean full gaps 10 and 18 (labels 53 and 61);
- rejected wheel-clean full gaps 4 and 16 (labels 47 and 59).

In particular the actual next gap 4 after 43 in the *unaltered* prime list is not rescued by any small-prime unit test in this altered prefix. This is a finite altered-prefix example, not a counterexample for consecutive primes.

```js
const W=105, w=BigInt(W), blank=()=>Array(W).fill(0n);
const mod=x=>Number((x%w+w)%w), gcd=(a,b)=>b?gcd(b,a%b):a;
const combine=(a,b,s=1n)=>a.map((x,i)=>x+s*b[i]);
const mn=(a,b)=>a<b?a:b, mx=(a,b)=>a>b?a:b;
function reflect(a,c){const o=blank();for(let i=0;i<W;i++)o[mod(c-BigInt(i))]=a[i];return o;}
function pref(T,t){
 if(t<=0n)return blank();if(t>=T.B+1n)return T.H.slice();
 if(!T.old){const r=blank();r[0]=1n;return r;}
 const o=T.old,B=o.B;
 if(t<=B+1n)return pref(o,t);
 const u=mn(t-B-1n,mn(T.a,B));
 return combine(o.H,reflect(combine(o.Hminus,pref(o,B-u),-1n),2n*B));
}
function grow(o,a){
 const B=o.B+a, u=mn(a,o.B);
 const H=combine(o.H,reflect(combine(o.Hminus,pref(o,o.B-u),-1n),2n*o.B));
 const Hminus=H.slice();
 if(a<=o.B){
  const at=o.B-a;
  const bit=combine(pref(o,at+1n),pref(o,at),-1n)[mod(at)];
  Hminus[mod(B)]-=bit;
 }
 return {old:o,a,B,H,Hminus};
}
function start(){const H=blank(),Hminus=blank();H[0]=H[1]=Hminus[0]=1n;return {B:1n,H,Hminus};}
function count(T,q,l,r,reject){
 l=mx(0n,l);r=mn(r,T.B);if(l>r)return 0n;
 const lo=T.B-r,hi=T.B-l,H=combine(pref(T,hi+1n),pref(T,lo),-1n);
 let sum=0n;
 for(let i=0;i<W;i++)if(gcd(mod(q+2n*(T.B-BigInt(i))),W)===1){
  if(!reject){sum+=H[i];continue;}
  const first=lo+BigInt(mod(BigInt(i)-lo));
  sum+=(first>hi?0n:(hi-first)/w+1n)-H[i];
 }
 return sum;
}
function kth(T,q,i,reject){
 if(i<1n||i>count(T,q,1n,T.B,reject))return null;
 let l=1n,r=T.B;
 while(l<r){const m=(l+r)/2n;if(count(T,q,1n,m,reject)>=i)r=m;else l=m+1n;}
 return l;
}
const edge=[];
for(const p of [2,3,5,7,11,13,17,19,29,31,37,43]){
 let x=p;for(let i=0;i<edge.length;i++){const z=edge[i];edge[i]=x;x=Math.abs(z-x);}edge.push(x);
}
let T=start();
for(const a of edge.slice(1,-1).reverse())T=grow(T,BigInt(a/2));
if(String([kth(T,43n,1n,false),kth(T,43n,2n,false),
           kth(T,43n,1n,true),kth(T,43n,2n,true)])!=="5,9,2,8")throw Error("fixture");
for(let seed=1;seed<=40;seed++){
 let s=seed,T=start(),A=new Set([0,1]);
 for(let j=0;j<12;j++){
  s=(48271*s)%2147483647;const a=s%20;T=grow(T,BigInt(a));
  A=new Set([...A].flatMap(x=>a>=x?[a+x,a-x]:[a+x]));
  for(let d=1;d<=Number(T.B);d++){
   let pos=0n,neg=0n;for(let x=1;x<=d;x++)if(gcd((2*seed+1+2*x)%W,W)===1){
    if(A.has(x))pos++;else neg++;
   }
   if(count(T,BigInt(2*seed+1),1n,BigInt(d),false)!==pos
      ||count(T,BigInt(2*seed+1),1n,BigInt(d),true)!==neg)throw Error("count");
  }
 }
}
let huge=grow(grow(start(),1n),2n**40n);
if(huge.B!==2n**40n+2n||huge.H.reduce((a,b)=>a+b,0n)!==5n)throw Error("wide basin");
```

A wheel-clean hole is only a hole whose **candidate label** passes this modular filter. What remains is to exclude hits by the next genuine consecutive-prime gap in the actual prefix.
