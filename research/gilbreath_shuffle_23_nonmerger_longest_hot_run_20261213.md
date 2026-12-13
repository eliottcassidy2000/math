# Nonmerging 2/3 shuffles have longer hot runs

Use m twos and h threes in a uniformly random order, starting the image from [0,3]∩Z. The [exact survival criterion](https://github.com/eliottcassidy2000/abstract-structures/commit/8a70e6218dab46c9c290138a5e7aceb69c1cd47a) requires every interior run of threes to have even length. The [terminal-shape note](https://github.com/eliottcassidy2000/math/commit/ece04eb16f78de40e7934875523ed8200f58a253) keeps the two endpoint parities. Here we keep the longest run as well.

## Exact conditional law

Fix the parities e_0,e_m in {0,1} of the initial and final runs, with e_0+e_m≡h mod 2, and condition on nonmerger. Put s=(h−e_0−e_m)/2 and ignore the empty case s<0. Divide interior run lengths by two, and subtract the prescribed parity then divide by two at the two endpoints. The result is exactly a uniform weak composition of s into m+1 boxes. Each eligible word maps to one composition and vice versa. Let M be the largest **interior** run of threes (zero if none). The number of words with M<2k for k≥1 is
```
sum_{j=0}^{m−1} (−1)^j C(m−1,j) C(m+s−jk,m).
```
The unrestricted denominator is C(m+s,m). This is ordinary inclusion-exclusion: force each of j selected internal boxes to carry at least k pairs, then subtract k from each. The two endpoint boxes remain unbounded in this test but explicitly marked.

## Extreme-value scale and comparison

Suppose m/(m+h)→p∈(0,1), and set q_m=s/(m+s). If k_m is an integer sequence with (m−1)q_m^{k_m}→λ∈(0,∞), the number of interior runs of length at least 2k_m converges to Poisson(λ), and P(M<2k_m)→exp(−λ). This is a lattice law; a continuously centered Gumbel limit without selecting a phase is not asserted.

For proof, the probability that j specified boxes have at least k_m pairs is (s)_{jk_m}/(m+s)_{jk_m}, where the symbol denotes a falling factorial. For each fixed j this is q_m^{jk_m}(1+O_j((log m)²/m)), since k_m=O(log m) and s is proportional to m. Thus the factorial moments of the exceedance count converge to λ^j. The same proof gives joint Poisson counts in disjoint macroscopic ranges of run indices by choosing marked boxes in those ranges. At this threshold the two endpoint runs contribute probability O(1/m), so including them gives the same limit. Shifting the parity pair changes s by at most one; at the logarithmic threshold it does not change the limiting Poisson parameter. Thus the limit also holds without conditioning on a particular surviving rail or terminal triple, although the terminal-triple probabilities themselves oscillate.

For the first-order maximum, apply a union bound just above the logarithmic threshold and the first two factorial moments just below it. With nonmerger conditioning, the longest run divided by log m converges in probability to
```
2 / log((1+p)/(1−p)).
```
Without nonmerger conditioning, raw run lengths form a uniform composition of h into the same m+1 boxes. Apply the same argument with s replaced by h and no factor two: the limit is 1/log(1/(1−p)). The conditioned value is strictly larger at every interior p, since (1−p)(1+p)<1. At a half-and-half mixture the ratio is 2 log 2/log 3≈1.262. Thus the exponential cost of a surviving rail is accompanied by a measurable change in the internal chronology, not only by its terminal parity mark.

The [archived dyadic critical-run clock](https://github.com/eliottcassidy2000/math/blob/bede7609a6a0d27941fcb95edd4500da379a8fbb/01-canon/theorems/THM-3343-shifted-donor-rotation-bisects-exactly-the-dyadic-annuli.md) suggested retaining run lengths as first-class timing data instead of only a parity class. Here the sampling law is a conditioned weak composition, not the archive’s Hamming-layer measure and not a model of consecutive primes.

## Replay

For every binary-driver word of length 1 through 14 with at least one 2 (32,752 words), tabulate the internal maximum on survivors by (m,h,e_0,e_m). For each possible parity pair and k=1,…,h+2, compare the exact binomial formula to the tabulated count. All 1,330 comparisons passed. A compact replay:

```js
const C=(a,b)=>{
 if(a<0||b<0||b>a)return 0;
 let z=1; for(let i=1;i<=b;i++)z=z*(a-i+1)/i;
 return Math.round(z);
};
let tests=0,words=0;
for(let n=1;n<=14;n++){
 let H=new Map();
 for(let w=0;w<2**n-1;w++){
  let m=0,h=0,q=0,R=[];
  for(let i=0;i<n;i++){
   if(w>>i&1){h++;q++;} else {m++;R.push(q);q=0;}
  }
  R.push(q);words++;
  if(R.slice(1,-1).some(x=>x&1))continue;
  const key=[m,h,R[0]&1,q&1,Math.max(0,...R.slice(1,-1))].join();
  H.set(key,(H.get(key)||0)+1);
 }
 for(let m=1;m<=n;m++){
  const h=n-m;
  for(let e=0;e<=1;e++){
   const t=(h&1)^e,s=(h-e-t)/2;
   for(let k=1;k<=h+2;k++){
    let x=0,y=0;
    for(let j=0;j<=m-1;j++)x+=(-1)**j*C(m-1,j)*C(m+s-j*k,m);
    for(let L=0;L<2*k;L++)y+=H.get([m,h,e,t,L].join())||0;
    if(x!==y)throw Error([n,m,e,t,k,x,y]);
    tests++;
   }
  }
 }
}
if(words!==32752||tests!==1330)throw Error([words,tests]);
```
