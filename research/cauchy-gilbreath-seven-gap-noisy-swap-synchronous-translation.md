# Three fresh comparisons and a common translation for the seven-gap twins

This extends the [actual prime twins](https://github.com/eliottcassidy2000/math/blob/549a411cb44013ae5e2e6a015c90c7c3ada54d05/research/gilbreath-seven-gap-first-crossing-prime-twin-audit.md), combining the [integer carry vs. parity distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/1a1b51a52ad370574e8705386062e029b10d3af0/abstract-concepts/gilbreath-two-boundary-trace-pascal-and-integral-carry.md) with the noisy chord-read distinction between independent observations and rereading a probe.

## The exact noisy bank, without storing wall heights

Let a seven-gap window have the half-gap inventory {1,1,2,3,4,5,6}, first and last half-gap 1, and position-wise parities (1,0,0,1,1,0,1). Assume its eight prime positions are admissible modulo 3 (automatic if all are primes >3). Index gaps from 1.

There are twelve potential orders: assign 2,4,6 to slots 2,3,6 and independently assign 3,5 to slots 4,5. Compute the offsets (start at 0 and add twice each half-gap). Ten orders cover all residues mod 3 and are impossible; the survivors are
```
(1,2,4,3,5,6,1) -> left wall (1,1,1,0,0,0,3)
(1,2,4,5,3,6,1) -> left wall (1,1,1,0,0,0,1).
```
There is no need to assume or store any wall heights. The three distinct order probes
```
g4 < g5,    g4 < g3,    g3 < g5
```
are all true in the first cone and all false in the second. One wrong answer is corrected by majority. Three reads are necessary even with feedback: after any first truthful common reply, if it exists, the second read can be ambiguous; if the first probe separates the two states, follow the branch truthful for one state and using its one lie for the other. On the second read the latter can answer truthfully, while the former can use its still-available lie to follow. Thus two reads can never distinguish them with one arbitrary error. This is a promise result, not a full width-seven decoder.

## A synchronous progression with every interloper forced composite

Take starting primes A=2129507, B=467627 from the original certificate. Use the SAME translation T of both starts. The marked offsets relative to A and B are respectively (0,2,6,14,20,30,42,44) and (0,2,6,14,24,30,42,44).

With T a nonnegative multiple of M=324884062230, all interlopers are composite by the fixed prime bank (2,3,5,7,13,17,19,23,83,193), whose product is M. Every omitted position at odd offset is even; at even offsets the odd positions are covered by the bank, as verified below. The 16 marked positions jointly occupy 1,2,4,5,6,9 classes mod 2,3,5,7,11,13 respectively (for larger primes cardinality 16 suffices). For primes dividing M no form is zero; at all other primes multiplication by M simply permutes residues. Hence the 16 forms in the single variable k=T/M are jointly admissible. The prime-tuples conjecture would give infinitely many such synchronous translates with both windows consecutive, preserving the different first-crossing statuses. The given translate T=0 is unconditional; infinitude is not.

Ten fixed prime guards are optimal on a progression through T=0 in the model where each omitted position must have a known fixed prime divisor for every translate. The ten interlopers (2129511,2129515,2129519,2129531,2129543,467639,467647,467653,467659,2129516) have pairwise disjoint prime-divisor sets (equivalently they are pairwise coprime). They must each have a different fixed guard at T=0. The claim does not optimize differently based progressions or variable divisors.

## Exact replay (JavaScript)

```js
const assert=x=>{if(!x)throw Error("audit")};
const A=[2129507,467627], M=324884062230;
const B=[2,3,5,7,13,17,19,23,83,193];
const expect=["1,2,4,3,5,6,1","1,2,4,5,3,6,1"];
function offsets(g){let s=0;return [0,...g.map(x=>s+=2*x)]}
function wall(g){let w=[];while(g.length){w.push(g[0]);
  g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));}return w;}
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)
  if(n%d===0)return false;return true;}
function gcd(a,b){return b?gcd(b,a%b):a}
let seen=[];
for(const u of [2,4,6]) for(const v of [2,4,6]) if(u!==v)
for(const w of [3,5]) {
 const g=[1,u,v,w,8-w,12-u-v,1];
 if(new Set(offsets(g).map(o=>o%3)).size<3)seen.push(g.join());
}
assert(String(seen.sort())===String(expect));
const windows=expect.map(s=>offsets(s.split(",").map(Number)));
assert(String(expect.map(s=>wall(s.split(",").map(Number)).join("")))
       ==="1110003,1110001");
assert(B.every(prime)&&B.reduce((a,b)=>a*b,1)===M);
let H=[];
for(let i=0;i<2;i++) for(let h=0;h<=44;h++){
 let n=A[i]+h;
 if(windows[i].includes(h)){assert(prime(n));H.push(n);}
 else assert(B.some(b=>n%b===0&&n>b));
}
assert(String([2,3,5,7,11,13].map(p=>new Set(H.map(n=>n%p)).size))
       ==="1,2,4,5,6,9");
assert(B.every(p=>H.every(n=>n%p)));
const packed=[2129511,2129515,2129519,2129531,2129543,
  467639,467647,467653,467659,2129516];
assert(packed.every(n=>!H.includes(n)&&A.some(a=>a<n&&n<a+44)));
assert(packed.every((n,i)=>packed.slice(i+1).every(m=>gcd(n,m)===1)));
```

The result is about translated prime blocks, not the limiting wall anchored at prime 2.
