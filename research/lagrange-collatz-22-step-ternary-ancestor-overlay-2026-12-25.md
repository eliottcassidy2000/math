# A ternary ancestor overlay for the low-reserve Collatz ledger

2026-12-25. The [35-class dispatch](https://github.com/eliottcassidy2000/each-problem/commit/18112f7399e83d27e3c26f9044f63f5335302afb) leaves an upper density below 1.329% among odd starts. A single start-side ternary bank lowers this to **1.079206764%**, without rerunning its forward compiler. This is an upper density of profiles not excluded as the least positive nonconvergent seed, not a density of divergent orbits.

## Literal reverse dictionary

Use the ordinary shortcut map: the inverse moves are E(x)=2x and O(x)=(2x-1)/3, with the latter allowed when x=2 mod 3. A word of length h with k occurrences of O is affine, (2^h n-b)/3^k. Starting with b=0, append E by doubling b and append O by replacing b by 2b+3^k with k the count before the append. It is enough to test the final numerator modulo 3^k. To see this, the full numerator is the earlier numerator times a power of 2 minus a multiple of the earlier denominator. Thus integrality at the end forces integrality at every prefix. Every O produces an odd integer, so reversing the word by actual forward shortcuts recovers n. Positivity at the end gives positivity going back up those forward steps.

Stop at the first strict slope crossing 2^h<3^k. The congruence is one class r=b(2^h)^(-1) mod 3^k. For each chosen cylinder in the depth-22 bank the least positive representative r already gives 0<(2^h r-b)/3^k<r; slope gives the same inequality on every lift. No stopping-time sampling assumption enters. A branch can be discarded if the all-O completion to length 22 fails the slope test: no shorter extension can then cross.

There are 14,764 first-slope-crossing words. Sort their cylinders by ternary depth and drop any cylinder contained in an earlier one. The disjoint counts at depths 1,2,4,6,7,9,11,12,14 are respectively 1,1,1,2,8,28,124,602,2498. The initial depth-1 cylinder is n=2 mod 3, already excluded in the old ledger. The remaining cylinders cover 639176/(2·3^13) of the classes with n≠2 mod 3, a little more than one fifth. At depth two we recover n=4 mod 9 using OOE in the forward direction from (8n−5)/9; a different depth-four witness is n=10 mod 81, with ancestor (64n−73)/81. No assertion that these individual low-depth witnesses are new.

## Exact intersection

The unresolved part before the ternary overlay is defined by dyadic data and the filter n≠2 mod 3. This includes the second-seam parity predicate: condition on the finite valuation of the witness plus one, then on its odd part modulo four; the remaining unbounded valuation tail has vanishing density. CRT thus multiplies the residual mass by one minus the ternary proportion, including on every finite truncation used to bound the original tail. The one already ternary-refined rail (3,2) must be handled explicitly: restore the old n=4 mod 9 deduction of 1004790/(6·96·8388608), cited in the [concurrent ternary refinement](https://github.com/eliottcassidy2000/each-problem/commit/b79c771f720a1931a0e6bcb59093c32e01f898ee) and [its dyadic ledger](https://github.com/eliottcassidy2000/each-problem/commit/24034c6b9aff3c18714c6a5d1dfbb9286149c87a). The new bank contains that same cylinder, so restoring it before multiplication does not surrender any prior certificate. The new exact upper density is 2144133023385218112848890973725982369275/198676759305355727740839035978188106760192.

## Replay

The two representative checks per retained class replay the literal inverse arrows and their forward return. The affine inequality and CRT carry these checks to every lift.

```js
console.log((()=> {
const H=22;
const P=Array.from({length:H+1},(_,i)=>3n**BigInt(i));
const Q=P.map((_,i)=>2n**BigInt(i));
const hits=[];
function visit(h,k,b,w) {
  if (Q[h]<P[k]) {
    const r=b*((P[k]+1n)/2n)**BigInt(h)%P[k];
    hits.push({h,k,b,w,r});
    return;
  }
  if (h===H || Q[H]>=P[k+H-h]) return;
  visit(h+1,k,2n*b,w+"0");
  visit(h+1,k+1,2n*b+P[k],w+"1");
}
visit(0,0,0n,"");
hits.sort((a,b)=>a.k-b.k||a.h-b.h);
const seen=P.map(()=>new Set());
let checks=0;
for(const {h,k,b,w,r} of hits){
  if(seen.slice(1,k+1).some((s,i)=>s.has(r%P[i+1])))continue;
  seen[k].add(r);
  const z0=(Q[h]*r-b)/P[k];
  if ((Q[h]*r-b)%P[k] || z0<1n || z0>=r) throw Error("affine endpoints");
  for (const n of [r,r+P[k]]) {
    let x=n;
    for(const c of w){
      if(c==="0") x*=2n;
      else {
        if(x%3n!==2n)throw Error("inverse");
        x=(2n*x-1n)/3n;
      }
    }
    if(!(x>0n && x<n))throw Error("smaller");
    for(let j=0;j<h;j++)x=x%2n?(3n*x+1n)/2n:x/2n;
    if(x!==n)throw Error("return");
    checks++;
  }
}
const m=seen.findLastIndex(s=>s.size);
const u=seen.slice(2,m+1).reduce((a,s,i)=>a+BigInt(s.size)*P[m-i-2],0n);
const v=2n*P[m-1];
if(hits.length!==14764 || checks!==6530 || u!==639176n || v!==3188646n)throw Error("census");
const p=1656108602778000320005020747579445n,q=124615124604835863084731911901282304n;
const b=1004790n,c=6n*96n*8388608n;
let N=(p*c+b*q)*(v-u),D=q*c*v;
function gcd(a,b){return b?gcd(b,a%b):a}
const g=gcd(N,D);
return {checks,hist:seen.map(s=>s.size),upper:[String(N/g),String(D/g)]};
})());
```

Archive lenses: [hierarchical clocks](https://github.com/eliottcassidy2000/math/commit/1d62da1b7ab4d1355c263879d5a31ee4a9da69ee) illustrate factoring only once the right coordinates are kept; [diagonal tiling equivalences](https://github.com/eliottcassidy2000/math/commit/9ca37b535e335deca68965cbe6315dccf5f8f483) distinguish a physical support from its summary; [degree-dependent moment detection](https://github.com/eliottcassidy2000/math/commit/0c76311af1051674bd37327f0042f53b247db033) is a warning not to extrapolate a bounded bank to complete coverage. The [Plasma fair-walk coupling](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p01_one_random_start/fair_walk_coupling.tex) is a distinct restart-law argument: it matches orbits after a random cutoff with high probability; this note pairs literal integers within exact arithmetic progressions.
