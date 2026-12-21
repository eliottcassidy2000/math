# Unequal-shore one-cell defect: complete divisor-sum count and binary-collapse law for k versus two

Generalizes [Euler's exact five-site unequal-shore scan](https://github.com/eliottcassidy2000/math/blob/d213fa931996a79930d81828118a647732b6a8a1/research/euler-gilbreath-unequal-shores-full-grid-and-five-site-defects.md) and the [equal-spacing divisor staircases](https://github.com/eliottcassidy2000/math/blob/ade61507f05ac29bee0e0ef7330884bc49c3a3f8/research/gilbreath-shore-rigidity-exact-boundary-divisor-staircases.md). For k≥3 unequal old shores, two alternate shores, and n=2k−1 indices (one missing rectangular grid cell), there is an exact all-k classification. Up to translation, scaling by the common lattice unit and **one fixed slope orientation**, the number of raw words is
```
2σ(k)+2σ(k−1)−2k+2τ(k−1).
```
Exactly **2k+2** of these have literal binary depth three, of which precisely four have zero third row. The remaining 2k−2 are pin-point curvature-defect patterns, not arbitrary third-row shapes. Include the opposite sign by doubling these word counts.

## 1. Exact unequal shore grid enumeration

Orient the slope difference upward. As in Euler, normalize indices by the slope difference to get integer sets A,A+d (d positive) with multiset union [0,2k−2] plus one extra index j. If j lies within the interval one index is covered twice and either of the two marked columns can be selected; if outside, that single extra site is unused. Each old shore occurs in at least one actual index. The complete column supplies k old levels, so index differences along it are integral. There are k−1 old levels present in both columns and d≤2k−2.

Split by residue modulo d. Every residue-chain multiset must have even cardinality, since each a∈A places a domino joining a,a+d along its chain. Thus the ordinary interval must have exactly one odd-length residue chain; all other chains are even. Write n=qd+s (0≤s<d). If q is even, precisely the first s chains are odd, so s=1 and d|k−1 with d>1. If q is odd, the last d−s chains are odd, so d−s=1 and d|k. Conversely both classes of step sizes meet the requirement, with the unique odd chain at residue0 or d−1 respectively.

Every even chain is tiled uniquely by adjacent dominoes, starting at its first site. Write the odd chain length L=2h+1. Exactly three kinds of completion exist:
* add one extra site just before the chain (one forced adjacent tiling);
* add one extra site just after it (one forced adjacent tiling);
* duplicate an interior site at odd zero-based chain index j=1,3,...,L−2 (h choices). It is covered by two adjacent dominoes; choose which of the two old shores is used there (two choices).

This is exhaustive: the one extra outside site must be adjacent to the chain since otherwise there is no domino covering it. For an internal duplicate, scan the chain with a_i=c_i−a_(i−1), a_−1=0, c_i=1 except c_j=2. Values a_i must be binary, so exactly the listed odd j are legal; thereafter the alternating domino phase flips. Hence exactly L+1 marked solutions for each d.

For d|k, L=2k/d−1, contributing 2k/d. For d|k−1, d>1, L=2(k−1)/d+1, contributing 2(k−1)/d+2. Sum to the asserted divisor formula.

These marked counts are also distinct normalized raw words: two distinct alternative slopes each producing just two shores could accommodate at most four indices (one per alternative shore pair), whereas n≥5. A normalized word therefore determines its alternative slope and the two residual levels, so recovers d and the marked tiling including the selected duplicate. The opposite sign cannot duplicate a positive orientation by the same argument.

## 2. Literal binary third row: only d=1 or d=2 survives

Let the old normalized residual at index i be the chosen member of A, translated and divided by the gcd of all A differences. For d≥3 the gcd is1: the initial ordinary residues include consecutive old shore values. There are d−1 normal residues, and the one odd chain is at the beginning or end of each d-row.

If the odd residue is d−1, the first normal segment has values 0,1,...,d−2, the exceptional entry is x=d−1 or −1, and the next normal segment repeats 0,1,...,d−2. If x=d−1, a consecutive triple of curvature0 is adjacent to curvature d; if x=−1, the curvature d precedes the zero triple (−1,0,1). Both violate binary third-row collapse.

If the odd residue is0, its first value x=0 or−d is followed by normal values 1,...,d−1; the next exceptional value y is either0 or d, followed by normal1,... . If x=0 and y=0, a zero-curvature run precedes magnitude d; if x=0 and y=d, the zero curvature reaches y and the next magnitude is d. If x=−d, then y=d, and the initial magnitude d is followed by zero (for d=3, y already completes the needed consecutive triple). Thus all d≥3 fail.

For d=1, the outside completions give the two monotone staircase words with one endpoint omitted and normalized gcd2: second curvature is constantly1. For every internal duplicate at j=2t+1, A has consecutive even values until the phase flip, and consecutive odd values thereafter, with a gap of one at the flip; normalized gcd1. The ordinary raw increments alternate 0 and2, but one increment is1 and is flanked by zeros. Absolute second curvature is 2 everywhere except a pair of consecutive ones at the marked seam, with the row truncated at an endpoint if necessary. Third row is therefore a binary word with two separated ones (one at the left or right boundary if truncated). There are 2(k−1) nonzero cases plus the two zero outside completions: exactly 2k words at d=1.

For d=2, the two outside completions give the truncated 0,1,0,1,4,5,4,5,... mixed family, with absolute curvature constantly2. Every internal duplicate fails:
* odd residue0: at i=4t+2, relative to 4t the neighborhood starts 0,1,x,1,2 with x=0 or2. For x=0 the consecutive curvatures 2,2,0 contain jump2; for x=2 they contain 0,2.
* odd residue1: at i=4t+3 the neighborhood is 0,1,0,x,4,3 with x=1 or3. For x=1 the curvatures include 2,2,4; for x=3 they include 2,4. Again a jump of2 is forced.
All indicated neighbors exist because the duplicate is internal. The old normalized gcd is1 (ordinary and odd residue values supply adjacent values).

Thus d=2 contributes precisely two zero words (d=2 always lies in the allowed divisor set, because either k or k−1 is even). Combined positive orientation: 2k+2 binary collapses; four zeros; 2k−2 nonzero single-defect shapes. At k=3 these are exactly Euler's eight unequal-spacing normalized words.

## 3. Exact replay over all k≤100

```js
function gen(k){let n=2*k-1,out=[];const ds=Array.from({length:n-1},(_,i)=>i+1).filter(d=>k%d===0||d>1&&(k-1)%d===0);for(let d of ds){let chains=Array.from({length:d},(_,j)=>Array.from({length:Math.floor((n-1-j)/d)+1},(_,i)=>j+i*d)),odd=chains.findIndex(a=>a.length%2===1),C=chains[odd],base=[];for(let j=0;j<d;j++)if(j!==odd)for(let k=0;k<chains[j].length;k+=2)base.push(chains[j][k]);let cases=[{extra:C[0]-d},{extra:C.at(-1)+d}];for(let j=1;j<C.length;j+=2)cases.push({extra:C[j],dup:0},{extra:C[j],dup:1});for(let e of cases){let a=[];if(e.extra<C[0]){let v=[e.extra,...C];for(let i=0;i<v.length;i+=2)a.push(v[i])}else if(e.extra>C.at(-1)){let v=[...C,e.extra];for(let i=0;i<v.length;i+=2)a.push(v[i])}else{let j=C.indexOf(e.extra);for(let i=0;i<j;i+=2)a.push(C[i]);for(let i=j;i<C.length;i+=2)a.push(C[i])}let A=base.concat(a).sort((a,b)=>a-b);let g=A.slice(1).reduce((g,v)=>{let z=v-A[0];while(z){let t=g%z;g=z;z=t}return g},0);let b=[];for(let i=0;i<n;i++){let z=[i,i-d].filter(x=>A.includes(x));if(z.length===2)z=[z[e.dup]];if(z.length!==1)throw Error("tile");b.push((z[0]-A[0])/g)}let K=b.slice(2).map((v,i)=>Math.abs(v-2*b[i+1]+b[i])),r3=K.slice(1).map((v,i)=>Math.abs(v-K[i]));out.push({d,e,b,binary:r3.every(v=>v<=1),r3})}}return out}
function sigma(n){let s=0;for(let d=1;d<=n;d++)if(n%d===0)s+=d;return s}
function tau(n){let s=0;for(let d=1;d<=n;d++)if(n%d===0)s++;return s}
for(let k=3;k<=100;k++){
 let a=gen(k),b=a.filter(x=>x.binary),z=b.filter(x=>!x.r3.some(Boolean));
 if(a.length!==2*sigma(k)+2*sigma(k-1)-2*k+2*tau(k-1)||b.length!==2*k+2||z.length!==4||new Set(a.map(x=>x.b.join())).size!==a.length)throw Error("count "+k);
}
```

This is the old domino/Ferrers staircase and aliquot divisor sum in exact arithmetic form. Comparing the equal-spacing one-missing classification 4σ(l) with this unequal-shore 4σ(k)+4σ(k−1)−4k+4τ(k−1) explains why the two sides of the rectangular board are not interchangeable after marking the smaller one. The binary third row preserves a single missing-cell phase defect, a Rule 90 style local repair with literal integer magnitudes. Only Euler's small cases are certified actual consecutive primes; arbitrary k is a shape theorem, not a prime occurrence proof.
