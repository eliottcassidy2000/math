# Count every odd prime-power cyclic simplex-metric fiber by its shell partition

[Erdős's shell-connectivity theorem](https://github.com/eliottcassidy2000/math/blob/a0607c4defc0c617871be94254c64f5e62fe746c/research/circulant-tournament-all-prime-power-fibers-shell-connectivity.md) classifies all simultaneous Fourier reversals at odd prime powers. Here is a conditional-second-moment proof, an exact **all-order count by shell partition** without enumerating sign tapes, and a construction that realizes **every partition**. This is for labelled circulant tournaments, not arbitrary simplex metrics.

Let p be odd, n=p^e. The odd sign function a on Z/n is zero at 0 and ±1 elsewhere. Write A_j=E_j a for the average on residue classes mod p^j, A_0=0, and d_j=A_j−A_(j−1). The named metric permits precisely the sign transformations b=Σ ε_j d_j that are still tournaments: the cyclic metric fixes the squares of the nonconstant Fourier eigenvalues, and the eigenvalues within a packet are Galois conjugate, so their signs must flip together. See the [prime and prime-square dictionary](https://github.com/eliottcassidy2000/math/blob/4d4698222610e6ce35fce7481c81f806a3ac7833/research/circulant-tournament-simplex-metric-rigidity-prime-and-prime-square.md).

## Conditional second moments force the named ties

For a legal b, b²=a² pointwise. At every depth j, conditional orthogonality gives
```
E_j(a²) = A_j² + Σ_(i>j) E_j(d_i²),
E_j(b²) = (E_j b)² + Σ_(i>j) E_j(d_i²).
```
Thus (E_j b)²=A_j² at every node. If a parent mean is A≠0 and its running sign is s, the transformed mean at a child of mean B is sA+ε_j(B−A). If ε_j=s it is sB. If ε_j=−s, equality of squares would require (2A−B)²=B², hence A=B. So any split under a nonzero parent forces ε_j to equal the parent's running sign. At a zero parent any nonzero child takes sign ε_j.

By oddness the central coset stays zero, and noncentral cosets have nonzero means because they contain an odd number of signs. Therefore sign on a branch is set at its first nonzero digit b (its birth level) and never changes later. Join b to j if some branch born at b has a nontrivial mean split at depth j. Every legal set of packet signs is constant on each component of this graph. Conversely this rule passes every local step, so ends in a legal tournament. All e packets are nonzero by looking at the first noncentral children of the center. Thus the fiber has 2^c states for c components; a physical arrow of valuation b−1 reads just its component bit. One arrow per component suffices and is necessary noiselessly, regardless of adaptation.

## Every tie pattern can be built

For each block in a prescribed partition of the e levels, choose its maximum j as the hub. In one noncentral child of the center at each birth level b<j of that block, make the leaf sign depend only on digit j, with both signs used. Use the negative word on its conjugate child (and independently choose any additional child pairs). The average is constant at all intervening levels before j, splits exactly at j, and is constant thereafter on each resulting cylinder. At the hub births use constant words. These independent branch instructions make exactly the chosen stars b–j. Thus every set partition, including interleaved blocks, is realized. At size 81 for partition {1,2}|{3,4}, one first-half sign word is
```
++++----+++++----+++++----+++++----+++++
```
with the other half forced by oddness. Neither single packet flips, but either *pair* can flip. A test checking individually legal packets would therefore miss every nonconverse alias in this four-state fiber.

## Exact census without enumerating tournaments

Fix a candidate partition π. Count words whose actual shell partition refines π, i.e., all edges join levels within a block of π. For a branch born at b, store F_(b,j)(s), the number of unit sign words below a node of depth j with total s under this restriction. At depth e the distribution has one word at −1 and one at +1. At each parent, with child depth j, take the p-fold convolution of the child sum distribution when π(b)=π(j). Otherwise all p children must have the same sum, so place F_(b,j)(s)^p at sum ps. There are (p−1)/2 independent conjugate child pairs born at every b, so the count for π is the product of the branch totals, each raised to (p−1)/2.

Subtract more refined partitions in descending order of number of blocks to get the exact word count per actual partition. Divide each count by 2^c for its metric-fiber count. The partition is invariant inside its metric fiber: the legal sign group relative to any one chart is translated by an element of that same group, hence unchanged. This procedure enumerates partitions of the exponent e and sum histograms, **not** the 2^((p^e−1)/2) cyclic tournaments.

At 81, for fiber sizes 2,4,8,16, the exact counts are **549,651,313,296; 52,171,308; 39,492; 1**, respectively. The pattern {1,2}|{3,4} alone gives 144 charts or 36 four-state fibers. The 27 regression agrees with [the prime-cube census](https://github.com/eliottcassidy2000/math/blob/a7bd8ca4ed21c3035fe4ac301634b1c908043f4c/research/circulant-tournament-prime-cube-exact-simplex-metric-fibers.md).

```js
function census(p,e){
 const P=[];
 function grow(v,max){
  if(v.length===e){P.push(v);return;}
  for(let t=0;t<=max+1;t++)grow(v.concat(t),Math.max(max,t));
 }
 grow([0],0);
 P.sort((a,b)=>Math.max(...b)-Math.max(...a));
 const ref=(a,b)=>a.every((x,i)=>a.every((y,j)=>x!==y||b[i]===b[j]));
 const C=new Map(),H={};
 for(const pi of P){
  let tot=1n;
  for(let b=0;b<e;b++){
   let W=new Map([[-1,1n],[1,1n]]);
   for(let j=e-1;j>b;j--){
    if(pi[b]!==pi[j])W=new Map([...W].map(([s,c])=>[p*s,c**BigInt(p)]));
    else{
     let Z=new Map([[0,1n]]);
     for(let k=0;k<p;k++){
      const X=new Map();
      for(const [s,c] of Z)for(const [t,d] of W)X.set(s+t,(X.get(s+t)??0n)+c*d);
      Z=X;
     }
     W=Z;
    }
   }
   tot*=[...W.values()].reduce((a,b)=>a+b,0n)**BigInt((p-1)/2);
  }
  for(const [a,c] of C)if(ref(a,pi))tot-=c;
  C.set(pi,tot);
  const k=Math.max(...pi)+1;
  if(tot<0n||tot%(1n<<BigInt(k)))throw Error("partition count");
  H[k]=(H[k]??0n)+tot/(1n<<BigInt(k));
 }
 if(Object.entries(H).reduce((s,[k,c])=>s+(c<<BigInt(k)),0n)!==(1n<<BigInt((p**e-1)/2)))throw Error("total");
 return [Object.values(H).join(),C];
}
const [h27]=census(3,3),[h81,C]=census(3,4);
if(h27!=="3960,66,1"||h81!=="549651313296,52171308,39492,1")throw Error("census");
if([...C].find(([v])=>v.join("")==="0011")[1]!==144n)throw Error("tied packets");
```

Archive cues: [ordinary primality versus rotation invariance](https://github.com/eliottcassidy2000/math/commit/7eb13ff68f3a3e2832f57806fa46169ebccc9906), [marked Bott and Chan–Pak repairs](https://github.com/eliottcassidy2000/math/commit/341a7c27a61fe2fa29e8fe142e839365cf93e851), [the 15 unanchored Hadwiger phase probes](https://github.com/eliottcassidy2000/math/commit/c4b55e9127e1f539ed999e8f09bb5b9ccfab5b3c). These motivate assigning marks to the component, not merely counting packet-local successes.
