# First-drop phase transition on the square-marked Pell ladder

The [same two length-32 square joins on every rung](https://github.com/eliottcassidy2000/math/blob/5b089f778bb2c8ed9cb4c24f68b60a4c141bc993/research/collatz-sharp-square-join-every-rung-dyadic-isometry.md) leave every finite continuation available. Combining that 2-adic isometry with the [ballot count on the reciprocity ray](https://github.com/eliottcassidy2000/math/blob/99bd53ecd462e1cdb1c8df3bd4229cb648243ce6/research/collatz-reciprocity-ray-sharp-first-drop-tail.md) quantifies the remaining freedom. At any fixed rung the tail has entropy exponent H₂(log₃2), but when the rung grows with the queried continuation length there is a sharp Gaussian transition. These are actual first-drop statistics among square-marked starters, not proof of universal descent.

## Exact transfer to the two-square family

Fix k≥12 and put p=3k+3. A rung in the Pell progression fixes one j residue mod 2^(p−6). Write j=j_k+2^(p−6)t. In any complete block of 2^r consecutive t's, all r-bit continuations after the prefix (110)^k001 occur exactly once by the pinned isometry. This stays true with t an arithmetic progression of odd stride.

The prefix has no contracting coefficient, and gives a real log₂ multiplier credit
```
a_k=(2k+1) log₂3−(3k+3)=k log₂(9/8)+log₂(3/8).
```
Its smallest ratio after the completed rising blocks is immediately after the two even steps, where it is (9/8)^k /4>1. For a continuation w let S_l count its first l odd bits and put D_l=S_l log₂ 3−l. A starter with seed n≥3^(p+r) survives without a strict drop through time p+r exactly when a_k+D_l>0 for every 1≤l≤r. In one direction all affine carries are nonnegative. In the other direction the first crossing at s≤p+r has integer deficiency 2^s−3^h≥1 and carries at most 3^s−2^s, by comparison with the all-odd word. That forces an actual strict drop. Since the Pell recurrence grows exponentially in its exponent, moving the whole testing bank far enough out makes the condition hold for every seed there; no adjustment of the two joins is needed.

For fixed k the number surviving is Θ_k(2^(r H₂(α)) r^(−3/2)), α=log₃2. For the upper bound use the [weighted ballot estimate](https://github.com/eliottcassidy2000/math/blob/7b38a14cd16502c890e604edbd7fc6f373cb99cd/research/collatz-thin-orbit-logarithmic-ballot-improvement.md) with fixed credit a_k/log₂3. For the lower bound take all words with ceil(αr) odd bits, rotate after a minimum of the centered prefix sums, and divide by at most r preimages per surviving word. Stirling gives the same scale. For example at r=16 the numbers are 4228, 5019, 7943 at k=12,13,16, out of 65,536 in each case. Thus for any fixed k, the starters that never drop have density zero in that rung's Pell parameter: for each fixed r the asymptotic survivor fraction is the exact census divided by 2^r, and that bound tends to zero. Eventual arrival at 1 does not follow.

## Moving rung: exact leading transition

Under the complete-bank uniform measure the continuation is a fair binary word, with increments X_i equal to −1 or log₂3−1. Write
```
μ=1−(log₂3)/2,   σ=(log₂3)/2.
```
Then E X_i=−μ<0 and Var X_i=σ². The relevant cutoff is k/r near μ/log₂(9/8). If k=k(r) and (a_k−μr)/(σ√r)→z for a finite real z, the fraction of actual starters still above their seed at time p+r tends to Φ(z), the standard normal cumulative distribution function. Ratios k/r bounded away above or below the critical ratio give limiting fractions 1 or 0, respectively.

To prove it, write D_j for the random walk. The difference D_r−min_(0≤j≤r) D_j is the maximum of suffix sums. Its law equals the maximum of forward prefix sums by reversal of iid increments. For small θ>0 the mgf m=E exp(θX_i) is below one. The union bound gives Pr(max_(j≤r) D_j>A) ≤ exp(−θA) Σ_(j≥1) m^j, so the terminal-to-minimum correction is tight uniformly in r. The central limit theorem applied to (D_r+μr)/(σ√r) proves the claimed limit, because the correction divided by √r goes to zero in probability. All sampling claims concern uniformly complete Pell exponent banks sufficiently far out for the exact carry test. The sampling model does not assume consecutive starters are independent or that any single fixed integer's parity behaves randomly.

### Exact word-count replay (Node.js)

```js
function counts(k,R) {
  let a=[1n],out=[];
  for(let r=1;r<=R;r++){
    const b=Array(r+1).fill(0n);
    for(let h=0;h<a.length;h++)for(let u=0;u<2;u++){
      if(3n**BigInt(2*k+1+h+u)>2n**BigInt(3*k+3+r)) b[h+u]+=a[h];
    }
    a=b;out.push(a.reduce((x,y)=>x+y,0n));
  }
  return out;
}
for(const [k,c] of [[12,4228n],[13,5019n],[16,7943n]]){
  if(counts(k,16)[15]!==c) throw Error("rung "+k);
}
```
