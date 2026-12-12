# Gilbreath next-gap capacity: an exact fold criterion and a Pascal certificate

**Proved finite-seed statements; Gilbreath remains open.** Revisit the September [unimodular sign-chamber audit](https://github.com/eliottcassidy2000/math/blob/7b56d68c2a251a26011475cdf0735dd6101a906b/05-knowledge/results/forest_20260926_gilbreath.md), [Fermat/Lucas sea](https://github.com/eliottcassidy2000/math/blob/7b56d68c2a251a26011475cdf0735dd6101a906b/05-knowledge/results/gilbreath_fermat_platonic_20260926.md), and October's [fixed-gap hostile](https://github.com/eliottcassidy2000/math/blob/7b56d68c2a251a26011475cdf0735dd6101a906b/05-knowledge/results/gilbreath_depth_corrections_20261019.md). [Odlyzko's original verification](https://www-users.cse.umn.edu/~odlyzko/doc/arch/gilbreath.conj.pdf) tabulates the stabilization of small entries, while [Chase–Hunter–Tao](https://arxiv.org/html/2607.08712v1) isolate zero and two-valued traps and prove a random-model analogue. The route here is different: hold the already verified prefix fixed, and ask exactly which *next gaps* it can tolerate, even when the new column itself never enters the sea early.

## The exact next-gap theorem

Take an increasing seed of length N≥3, first term 2 and all later terms odd. Suppose its edge is 1 in all positive rows. In each difference row r write a_r for its rightmost entry, for r=1,...,N−2, omitting the final singleton. These a_r are even. Append one new value at even gap g>0 from the old last value; include g=0 as a formal endpoint for calculations. The only new left entry is the very last one. Its value is
```
|1−F(g)|,       F(g)=f_(a_(N−2))∘...∘f_(a_1)(g),     f_a(z)=|z−a|.
```
Indeed the new rightmost diagonal starts at g and each next value subtracts the corresponding old rightmost value before taking its magnitude. Thus exactly the gaps with F(g)≤2 are safe.

Define M=2+sum_r a_r. Then M is the largest safe gap, and **every even gap in [0,M] is safe if and only if**
```
a_i ≤ 2+sum_(j>i) a_j        for all i.
```
This is not merely sufficient. Pull back the terminal safe set {0,2} through the folds from last to first. If the current safe set is the even interval [0,R], pulling it through f_a gives [max(0,a−R),a+R] on the even lattice. If a>R, a hole opens. Once there is any hole h in [0,R], its translated copy a+h is a hole after the next pullback, since f_a(a+h)=h. At every step the largest safe point increases by a. This proves the equivalence and M.

More precisely, at the first failing inequality encountered *backwards*, let R=2+sum of the entries already processed. At that step the largest hole is a−R−2. Every earlier fold just translates the largest hole by its a, since above a the preimage is exactly the translated old set and all other holes are below a. Thus there are exactly R+1 consecutive even safe candidates in the uppermost run ending at M. For a failed inequality this may leave genuine interior holes: the safe prefix (2,3,5,9,17,19) has right profile (2,6,2,0), and the next gaps 0,4,6,8,10,12 are safe while the positive gap 2 is not.

## A single early zero/two row gives a large certificate

Suppose row r has leading 1 and its remaining m=N−r−1 entries in {0,2}. Reverse that tail and divide by two to get the bit column v. All the even right entries of the remaining triangle are exactly 2P_m v, where
```
(P_m)_(i,j)= binom(i,j) mod 2,   0≤j≤i<m.
```
This follows by iterating XOR inward from the right edge. The final singleton 1 is not included. The matrix is involutory, with the Lucas subset structure; a bit-mask butterfly computes the entire right tail in O(m log m). Every tail entry is ≤2, so all of its suffix inequalities hold automatically.

Let G be the largest initial consecutive gap of the prefix. All earlier a_i are bounded by G, by nonexpansion of the maximum of nonnegative differences. Consequently if
```
2+2 wt(P_m v) ≥ G,
```
there can be no backward violation anywhere, and the full next-gap interval [0,M] is certified. In particular if this displayed bound dominates both G and the next actual gap, the unit edge extends by induction. The right-hand capacity can be hundreds of times the actual gap bound even if the small gaps that make the terminal left edge possible look unstructured. A uniform prime-specific lower bound for this *transformed* weight, plus a guaranteed early zero/two row or an alternative bound on the actual right profile, is still missing. For a uniformly drawn sea word only, P_m preserves uniformity and the weight is exactly Bin(m,1/2); this is not a model justified for prime tails.

## Tournament and modular dictionary

* The marked comparisons along a candidate's new diagonal give the signs of g−a_1 and each subsequent difference against a_i. On every resulting real interval of g those signs give a single affine branch with slope +1 or −1. This is the one-variable restriction of the archive's signed matrix chart. The scalar comparisons within the two values are transitive; completing to an ordinary tournament adds no gap magnitude. The backward fold criterion retains the break locations that an unsigned tournament loses.
* At an odd wheel modulus W coprime to the old last prime p, permitted endpoint residues give the exact candidate gap classes by the multiplication-table coordinate u=(p+g)/p mod W: g≡p(u−1) mod W. Add the even constraint by CRT. For a finite numeric cap B one can test these candidate gaps against the safe interval or the complete fold preimage. Every allowed class recurs indefinitely, whereas M is finite; the wheel without the cap cannot certify safety. This is a literal separation of modular table information and metric information, not a claim of a modular obstruction to the conjecture.

## Exact replay

Check 19,531 profiles and 283,203 point decisions against literal folds. The sampled actual prime prefixes give:

| Prefix length | Last prime | Sea row | Prefix maximum gap | Pascal tail bound | Largest safe gap | Actual next gap |
|---:|---:|---:|---:|---:|---:|---:|
|25|97|5|8|22|32|4|
|100|541|11|18|84|134|6|
|1000|7919|35|34|956|1024|8|
|10000|104729|65|72|9936|10000|14|
|50000|611953|95|114|50266|50404|4|
|100000|1299709|97|114|100144|100282|12|

No sample has an interior hole. In the last sample all even gaps through 100282 would preserve the edge for **one** extension, not arbitrarily many. This is a robustness computation, not a new verification record. The next proof target is a deterministic connection between the prime-source modular labels and the weight of the reverse-Pascal vector, not just its parity.

```js

function testCaps(a,g){let z=g;for(const x of a)z=Math.abs(z-x);return z<=2;}
function radius(a){let R=2,h=-1;for(let i=a.length-1;i>=0;i--){let x=a[i];if(h>=0)h+=x;else if(x>R)h=x-R-2;R+=x;}return {R,h};}
let checks=0,profiles=0;
for(let n=0;n<=6;n++)for(let mask=0;mask<5**n;mask++){
 let j=mask,a=[];for(let i=0;i<n;i++){a.push(2*(j%5));j=Math.floor(j/5);}
 let {R,h}=radius(a),bad=-1;
 for(let g=0;g<=R+2;g+=2){const yes=testCaps(a,g);if(g>R&&yes)throw Error("too far");if(g<=R&&!yes)bad=g;checks++;}
 if(bad!==h||!testCaps(a,R))throw Error([a,h,bad]);profiles++;
}
const f=new Uint8Array(1500001),pr=[];for(let j=2;j<f.length;j++)if(!f[j]){pr.push(j);for(let k=j*j;k<f.length;k+=j)f[k]=1;}
function primeCap(N){
 let ar=Int32Array.from(pr.slice(0,N)),n=N,r=0,G=0,a=[];
 while(n>1){
  for(let j=0;j<n-1;j++)ar[j]=Math.abs(ar[j+1]-ar[j]);n--;r++;
  if(ar[0]!==1)throw Error("prime edge");
  a.push(ar[n-1]);
  let high=0;for(let j=1;j<n;j++)high=Math.max(high,ar[j]);
  if(r===1)G=Math.max(high,1);
  if(high<=2)break;
 }
 let b=Array.from({length:n-1},(_,j)=>ar[n-1-j]/2);
 for(let k=1;k<b.length;k*=2)for(let j=0;j<b.length;j++)if(j&k)b[j]^=b[j-k];
 const tail=2+2*b.reduce((x,y)=>x+y,0);
 const diag=a.slice(0,-1).concat(b.map(x=>2*x));
 const s=radius(diag);
 if(N<100&&(s.h<0)!==diag.every((_,i)=>diag[i]<=2+diag.slice(i+1).reduce((x,y)=>x+y,0)))throw Error("criterion");
 if(!testCaps(diag,pr[N]-pr[N-1]))throw Error("actual next");
 return {N,p:pr[N-1],depth:r,G,tail,limit:s.R,lastHole:s.h,next:pr[N]-pr[N-1]};
}
return {profiles,checks,prime:[25,100,1000,10000,50000,100000].map(primeCap)};
```
