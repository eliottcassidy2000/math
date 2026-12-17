# Exact-endpoint depth-eight Gilbreath audit: nine fixed bits, five adaptive

Pin the first prime at 2, give the exact terminal prime, and allow any increasing tape of primes, not necessarily consecutive. Promise the seven earlier wall heights are all one. The task is to tell whether the depth-eight height is one, querying individual binary digits of the input primes. Among the low five bits (bits 0–4), the sharp worst-case budgets are **9 fixed** and **5 adaptive**, even when the fixed menu can depend on the known terminal prime. Both lower bounds occur at endpoint **67**. One common optimal fixed bank for all endpoints is: bits 1,2 of site 5, bits 1,2,3 of site 6, and bits 1,2,3,4 of site 7, with zero-based indexing. Bits numbered 0 on these sites are known to be odd.

## No bound on the candidate endpoint was assumed

Take a confirmed prefix and denote the old right-edge entries by c_0,…,c_(n−1). Appending x updates its new right edge by s_0=x and s_(j+1)=|s_j−c_j|. To append a prime and obtain wall height one, work backwards from s_n=1 and replace each value y by c_j+y and, if nonnegative, c_j−y. Finally discard nonprimes and values not exceeding the old endpoint. This inversion is exact. The numbers of prime prefixes after depths 1 through 7 are 1,1,1,1,3,8,28. Continuing once more with target one gives 150 successes, on just 24 distinct terminal primes (23 through 131, not all primes in that interval). At other endpoints the answer is automatically no. At those 24 endpoints, use **all** 28 admissible prefixes that end below the given endpoint, not just the successful ones. Thus there is no height cap and no input prime cutoff in the decision problem.

The 28 prefixes are already distinct modulo 32, but not modulo 16. Even with the entire **wall** orientation word supplied for free, modulo 16 is insufficient: the tapes
```
2 3 5 7 11 17 29 47 71     height 1
2 3 5 7 11 17 29 31 71     height 17
```
agree in every input residue mod 16 and every comparison at the left wall. In fact, the first such pair at mod 16 when the rival height is unrestricted ends at 59 and gives 1 versus 5; the displayed pair at 71 ties the *apex* residue as well. This fixes the endpoint **integer**, not just its residue, so it is not explained by the [large endpoint lift](https://github.com/eliottcassidy2000/math/blob/d9ab1a8282760ef98cebf42742ae03ef52e50d26/research/gilbreath-first-hit-endpoint-lift-sharp-dyadic-precision.md). On the other hand this is not the [virtual-wall equal-span model](https://github.com/eliottcassidy2000/abstract-structures/blob/dff1056db08649d6902c693d22423b9e51ba1d6f/research/gilbreath-virtual-wall-full-residue-alias-sharp-depth-eight.md): the integers at the source sites here must really be prime, but they may omit other primes.

## An explicit modulo-eight lift, and where to find the new bit

Let z_t=[d^t_1<d^t_0] and X be signed forward difference. Along the certified unit wall and at the increasing initial tape, the wall correction in `|v−u|=(v−u)+2 max(u−v,0)` is exactly 2z_t. At each off-wall site put `b(t,j)=[d^t_j>d^t_(j+1)] · ((d^t_j−d^t_(j+1))/2 mod 2)` for t≥1, j≥1, and set b(0,j)=0. Off-wall heights at positive depth are even. For n=2^r, r≥1, the resulting formula is
```
d^n_0 ≡ a_n + 2 + 6 a_(n/2)
        + 2 Σ_{t<n} (−1)^(n−1−t) z_t
        + 4 XOR { b(t,j) : 1≤t<n, 1≤j, j is a binary submask of n−1−t }
        (mod 8).
```
This follows by expanding each correction with X and reducing the off-wall coefficients by Lucas. For the initial signed term, only endpoints, midpoint and (when present) the two quarter points can survive mod eight. Both quarter coefficients are 4 and their entries are odd, so their contribution cancels. The midpoint coefficient is 6: for r≥2, write it as 2 times the product of (2^(r−1)+j)/j for 1≤j<2^(r−1). Only j=2^(r−2) contributes 3 rather than 1 mod four, interpreting the canceled odd denominators mod four. For r=1 the signed coefficient is −2. This is an *interior* checksum in addition to the wall ledger, unlike the [mod-four anchored formula](https://github.com/eliottcassidy2000/math/blob/c06c85186f2c7926a237c253f0d354a98004c7c4/research/ramanujan-gilbreath-dyadic-apex-orientation-checksum.md).

Even all input residues mod eight plus the wall ledger cannot replace the new bit: at endpoint 41 keep (2,3,5,7,11,13,19), then use 31 or 23 before the endpoint. The heights are 1 and 5. And reading the mod-eight checksum is still not a height bound: at endpoint 53 keep (2,3,5,7,11,19,23), then use 37 or 29; the heights are 1 and 9. This does not contradict the [actual interior first-hit rejoin example](https://github.com/eliottcassidy2000/math/blob/4b3d6e3df6782221339089a872abd2cc8453dd5b/research/gilbreath-dyadic-first-hit-and-rejoin-consecutive-prime-witnesses.md); a rejoin is not our promise of unit wall at *every* earlier depth. Compare [Odlyzko's computational shortcut](https://doi.org/10.1090/S0025-5718-1993-1182247-7): additional *integer* bounds, not cyclic parity alone, certify unit heights.

## Exact replay

Encode the twelve available nonconstant bit positions. For a fixed menu, hit the bit-difference mask of each yes/no pair with the same endpoint. For adaptive reads, recurse on the two nonempty child fibers after each query, taking minimax; a monochromatic fiber is done.

```js
const D=a=>{let R=[];for(let b=a;b.length;b=b.slice(1).map((x,j)=>Math.abs(x-b[j])))R.push(b);return R;};
const prime=n=>{if(n<2)return false;for(let x=2;x*x<=n;x++)if(n%x===0)return false;return true;};
function next(a,t){
 let s=new Set([t]);
 for(const x of D(a).map(r=>r.at(-1)).reverse()){
  const q=new Set;for(const y of s){q.add(x+y);if(x>=y)q.add(x-y);}s=q;
 }return [...s].filter(p=>p>a.at(-1)&&prime(p));
}
let pre=[[2]],sizes=[];
for(let n=1;n<=7;n++){pre=pre.flatMap(a=>next(a,1).map(x=>a.concat(x)));sizes.push(pre.length);}
const U=pre.flatMap(a=>next(a,1).map(p=>[a,p])),end=[...new Set(U.map(u=>u[1]))].sort((a,b)=>a-b);
if(String(sizes)!=="1,1,1,1,3,8,28"||U.length!==150||end.length!==24)throw Error("prefix census");
const bits=a=>[5,6,7].reduce((m,i,j)=>m|((a[i]>>1&15)<<(4*j)),0);
const pc=m=>m.toString(2).replace(/0/g,"").length;
if(new Set(pre.map(bits)).size!==28)throw Error("mod 32 prefix ambiguity");
let F=[],bank=3|(7<<4)|(15<<8);
for(const p of end){
 const C=pre.filter(a=>a.at(-1)<p).map(a=>[bits(a),D(a.concat(p)).at(-1)[0]===1]);
 const dif=C.flatMap(([x,y],i)=>C.slice(i+1).filter(([z,w])=>w!==y).map(([z])=>z^x));
 if(dif.some(v=>!(v&bank)))throw Error("common fixed bank");
 let fixed=13;
 for(let s=0;s<4096;s++)if(pc(s)<fixed&&dif.every(v=>v&s))fixed=pc(s);
 const memo=new Map();
 function opt(L){
  if(L.every(x=>x[1]===L[0][1]))return 0;
  const k=L.map(x=>x[0]).join();
  if(memo.has(k))return memo.get(k);
  let best=Infinity;
  for(let i=0;i<12;i++){const b=L.filter(x=>x[0]>>i&1),a=L.filter(x=>!(x[0]>>i&1));
   if(a.length&&b.length)best=Math.min(best,1+Math.max(opt(a),opt(b)));
  }
  memo.set(k,best);return best;
 }
 F.push([p,fixed,opt(C)]);
}
if(String(F.find(r=>r[0]===67))!=="67,9,5"||F.some(r=>r[1]>9||r[2]>5))throw Error("budgets");
for(const p of end)for(const a of pre)if(a.at(-1)<p){
 const A=a.concat(p),B=D(A),n=8;
 let S=p+2+6*A[n/2];
 for(let t=0;t<n;t++){
  if(B[t][1]<B[t][0])S+=2*(-1)**(n-1-t);
  if(t)for(let j=1;j<n-t;j++)if((j&(n-1-t))===j && B[t][j]>B[t][j+1])S+=2*(B[t][j]-B[t][j+1]);
 }
 if((S-B[n][0])%8)throw Error("mod-eight checksum");
}
```
