# A batch of shared-driver folds has a sharp modular-silence budget

**Proved for an arbitrary common right driver.** The [two-track straddle telescope](https://github.com/eliottcassidy2000/abstract-structures/blob/dfcefbbd4ad3329481bc6098359aa2dfaa4f14e7/cards/marked-ray-escape/gilbreath-common-driver-straddle-budget.md) bounds losses for two named tracks. In a larger batch, the two old extreme tracks may cease to be extreme. Nevertheless the *new* diameter gives a sharp budget for sign disagreements hidden from every modular read.

Fix M≥2. Let X be a nonempty finite set of nonnegative integer heights in a single class a modulo M. A common driver b≥0 sends X to Y={|x−b|: x∈X}. A split is strict when b lies strictly between min X and max X; ties are not splits. A step is silent when Y is again contained in a single residue class, which can change. Write D=max X−min X=LM.

**Sharp budget.** In any chain of silent steps starting from diameter LM, at most L strict splits occur for even M and at most max(0,L−1) for odd M. These bounds include arbitrary gaps in the seed set and are attained on a complete progression.

### Local criterion and exact diameter

An outside driver is a common affine isometry on X, up to reflection. At a strict split, both signs occur, so the two output residues are a−b and its negative. Thus silence is equivalent to 2(b−a)≡0 mod M; if this fails the output has exactly two classes. Write A=min X, B=max X, and δ=dist(b,X). At a strict split the farthest point is one of the endpoints, giving

    diam(X) − diam(Y) = min(b−A,B−b)+δ.

For odd M, a silent strict driver is itself in the seed coset, at least M from both endpoints. When M is even it is either in that coset or in the midpoint coset. In the midpoint case both the endpoint clearance and δ are at least M/2. Hence every strict silent split reduces the diameter by at least M. For odd M there is no such split at diameter M; a strict silent fold ending at diameter zero must therefore start with diameter at least 2M, spending at least two units. This proves the upper bounds even when which seed gives the minimum changes. Transient modular disagreement followed by a return is different and is not covered.

### Exact reachability and fastest reduction for a complete progression

Start at X=A+M{0,1,...,L}. Translation or common reflection preserves this form. At a strict silent driver on the same coset, b=A+kM where 1≤k≤L−1, and the new progression is

    M{0,...,max(k,L−k)}.

At a midpoint driver, available only for even M, b=A+(k+1/2)M with 0≤k<L, and the new progression is

    M/2+M{0,...,max(k,L−1−k)}.

Each output contains the entire displayed progression because the two half-progressions start at the same minimum. For L≥2 the possible new lengths under strict silent steps are all integers in [ceil(L/2), L−1] for odd M and [floor(L/2), L−1] for even M; for L=1 only even M has a strict option, namely 0. Taking one unit off each time attains the maximal count. Taking the most central option gives the fastest reduction: ceil(log₂ L) strict steps to length 1 in the odd case, and floor(log₂ L)+1 strict steps to length 0 in the even case (L≥1). No shorter chain is possible because each step is bounded below by the corresponding monotone halving map.

Such finite driver words are realizable on a common model right tail. For a word b_0,...,b_(t−1), form the triangular right strip backwards, giving row i its leading value b_i and integrating the next row to the right with plus signs. Absolute differences recover the next row. For positive b_i the top tail entries are all positive, and translations of starting seeds/first driver can be used to keep top seeds positive. For the explicit optimal strict chains above, the drivers are positive while the input is nonnegative and the width is positive. This constructs positive half-gap tapes, without asserting prime realizability in general.

### An actual consecutive-prime batch with the extremal even budget

The three blocks
    (224443,224449,224461,224467,224473)
    (20071,20089,20101,20107,20113)
    (228799,228829,228841,228847,228853)
agree position by position mod 12, and their half-gap seeds are 3,9,15 before the identical right tail (6,3,3). The common driver word is (6,3,3). Modulo 6 all rows are silent, and the height sets are

    {3,9,15} → {3,9} → {0,6} → {3}.

Both strict splits use the opposite midpoint class and spend one diameter unit. Trial division verifies consecutivity on each entire interval. This is a batch of comparison tracks, not a run in one prime difference row. A hypothetical Cramér cap applied to the seed gaps would bound the number of hidden strict splits by the cap divided by 2M, but only for blocks with an identical right tail and silent modular reads. It would not by itself bound parity or odd-divisibility runs on consecutive window starts.

### Archive links

* [Delayed-carry prime pairs](https://github.com/eliottcassidy2000/math/blob/b552aea6d8641caf8553d256a6c16049972267f3/research/gilbreath_actual_prime_overlap_delayed_carry_depth_eight_20261214.md) and its [one-period depth-nine companion](https://github.com/eliottcassidy2000/math/blob/cd1ee960f51fae0679b1cd4a1976a6a9196398ce/research/gilbreath_delayed_carry_depth_nine_exact_one_period_20261214.md) keep the shared driver as a mark rather than replacing two windows by their residues.
* [Pinned split-sector flow](https://github.com/eliottcassidy2000/math/blob/77e6f1ac34d9df5030add8cf3fa4bd2ef45c59e5/research/heraclitus_two_sheet_cut_spectrum_pinned_arrow_flow_20261214.md) gives a separate example where marginal per-seed prices miss a global diameter constraint. Here the shared mark is the actual common driver, not an orientation assignment.
* [Signed Collatz on odd tables](https://github.com/eliottcassidy2000/math/blob/54028212c24a62295a1c58a2b8fada81020d2b52/research/signed_collatz_odd_table_conjugacy_rigidity_prime_power_three_20261214.md) also uses the sign involution with both branches marked. Here its fixed residues, the kernel of 2, distinguish odd from even M; the affine Collatz dynamics are not identified with folding.

### Replay

```js
function audit(){
 let checked=0;
 for(let M=2;M<=10;M++)for(let L=1;L<=8;L++)for(let mask=0;mask<(1<<(L-1));mask++){
  const x=[1,...Array.from({length:L-1},(_,i)=>i+1).filter(i=>(mask>>(i-1))&1).map(i=>1+i*M),1+L*M];
  const AP=x.length===L+1;
  for(let b=2;b<1+L*M;b++){
   const y=[...new Set(x.map(a=>Math.abs(a-b)))].sort((a,b)=>a-b);
   const alias=y.every(a=>(a-y[0])%M===0),silent=(2*(b-1))%M===0;
   if(alias!==silent)throw Error("alias");
   if(alias){
     const ell=(y.at(-1)-y[0])/M;
     if(ell>L-1||((M&1)&&L<2))throw Error("budget");
     if(AP&&y.length!==ell+1)throw Error("interval");
   }
   checked++;
  }
 }
 return checked;
}
console.log(audit()); // 94527
const p=[[224443,224449,224461,224467,224473],[20071,20089,20101,20107,20113],[228799,228829,228841,228847,228853]];
function isPrime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
let obs=[];
for(const P of p){let q=[];for(let j=P[0];j<=P.at(-1);j++)if(isPrime(j))q.push(j);
 if(q.join()!==P.join()||P.some((x,i)=>(x-p[0][i])%12))throw Error("labels");
 let x=P.slice(1).map((a,j)=>(a-P[j])/2);if(x.slice(1).join()!=="6,3,3")throw Error("tail");
 let w=[];while(x.length){w.push(x[0]);x=x.slice(1).map((a,i)=>Math.abs(a-x[i]));}obs.push(w);
}
console.log(obs); // [ [3,3,0,3], [9,3,0,3], [15,9,6,3] ]
```
