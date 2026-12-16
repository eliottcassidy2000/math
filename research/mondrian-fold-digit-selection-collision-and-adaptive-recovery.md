# Which one extra digit best distinguishes a Mondrian fold?

Fix the regular readings in the [all-digit Mondrian normal form](https://github.com/eliottcassidy2000/math/blob/f5e3be90c32e5a94de0543aa81a0deabbfdc71a4/research/ramanujan-mondrian-hidden-prime-folds-all-digits.md). An invertible local reparameterization and translation of the remaining reading give `y=s² mod p^k`, p odd, s uniform modulo p^k. Keep its k normalized digits, and optionally read ordinary base-p digits of **the normalized seam parameter s**. These are not promised to be raw physical seam-coordinate digits after undoing the nonlinear change of chart.

**Results.** For k≥2 the most significant digit is the unique best single ordinary digit for minimizing two-sample collisions. Reading it reduces the unmarked collision probability by a factor tending to p, whereas reading the least significant digit saves only one unit in the linear-in-k factor. For exact recovery, a fixed collection must read **all k** digits. Adaptive reading needs only **ceil(k/2)** in the worst case, and that is sharp. A resolved nonzero target of valuation 2a needs exactly a+1 adaptive digits; the zero target needs floor(k/2).

## Exact collision law for any one digit

Write C(j) for the probability of agreement of both y and the extra digit j (j=0 is least significant). Conditional on agreement in a nonzero valuation-2a layer, the two inputs are uniform in the same fiber, made of two root branches of size p^a. Their digits in positions <a vanish. Their digits in positions ≥k−a are uniform and independent for two samples, regardless of branch. Inside the fixed branch range, at position a the sign branches have distinct nonzero digits; at every higher fixed position, opposite branches have complementary digits summing to p−1. This last digit is uniform over p possibilities when averaging over unit roots in the layer, so the branches agree there with probability 1/p. Same-branch pairs agree on all fixed digits. Hence the conditional factor on the unmarked collision count for each layer is

    j<a: 1;   j=a: 1/2;   a<j<k−a: (1+1/p)/2;   j≥k−a: 1/p.

Each nonzero layer contributes `2(1−1/p)p^(-k)` to the unmarked probability. The zero target contributes `p^(-2ceil(k/2))`; its factor is 1 for j<ceil(k/2) and 1/p otherwise. Summing proves the arbitrary-digit formula and yields, for k≥2,

    C(0)   = p^(-k) [1+(k−1)(1−1/p)],
    C(k−1) = p^(-k) [(1+k(1−1/p))/p + (1−1/p)^2].

For j≥1, the top digit is no worse at any layer, and strictly better at a=1 for k≥3 if j is not the top digit. For j=0 the only advantage over the top digit is on the unit-root layer a=0. For k≥3 this is more than lost on a=1, where the least digit is constant and the top digit is uniform. For k=2 the zero fiber alone pays more than that unit-layer advantage. Example: at p=3,k=4 the unmarked count is 297 ordered pairs out of 81², the least digit leaves 243, and the top digit leaves 135. This is an optimization among the k ordinary digit positions, not arbitrary p-valued hashes.

## Exact recovery: fixed versus feedback

For every position j construct opposite roots with identical other digits: put `B=(p^k−p^(j+1))/2`, and take `s=B+p^j`, `t=B+(p−1)p^j`. The integer B is a multiple of p^(j+1), s+t=p^k, and the only differing digit is j. Therefore omitting any fixed position makes exact recovery impossible on some target, regardless of the other observed digits.

With feedback and y≠0 of valuation 2a, divide y by p^(2a). Read digit a to choose between the two nonzero unit roots mod p. Hensel's uniqueness then determines the unit root modulo p^(k−2a) on that branch, hence the low k−a digits of s. Read the a remaining high digits. The fiber has 2p^a candidates; a depth-a decision tree with p responses per digit cannot distinguish them, so a+1 is necessary. For y=0 only the high floor(k/2) digits are undetermined, and the fiber of size p^floor(k/2) gives the matching lower bound. Taking the maximum over targets proves ceil(k/2).

## Transfers, limitations, and replay

- [Adjacent-depth Rule 90 recovery](https://github.com/eliottcassidy2000/math/blob/bc9e4880d9635e438d530a57a1298653cde6acee/research/gilbreath-rule90-adjacent-depth-one-erasure-exact-budget.md) supplied the distinction between a permanent fixed bank and a targeted feedback query after the first report.
- [Tate thickness from incomplete reads](https://github.com/eliottcassidy2000/math/blob/a7baaa89bf4a66051553a279a289ac733bcd223d/05-knowledge/results/kaczynski_witt_tate_tame_blindness_and_wild_probe_20261214.md) separates a lost branch mark from lost precision. Here the first recovered digit chooses the sign; the last a digits restore precision.
- [Rooted four-cycle observations](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) and the [profinite collision ladder](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-profinite-collision-holder-ladder.md) motivate keeping named read positions and distinguishing average collisions from guaranteed recovery. Their conclusions are not transferred to integer tilings.

The fold chart is local at each hidden prime. These query bounds do not choose a seam graph, infer a positive real tiling from CRT, or give a SAT algorithm. Replay compares exact joint histograms at 77 small-prime digit positions and checks the single-differing-digit witnesses.

```javascript
function count(p,k,j){
 let C=0n,P=BigInt(p),K=P**BigInt(k),Z=P**BigInt(2*Math.floor(k/2)),U=(K/P)*(P-1n);
 C+=j>=Math.ceil(k/2)?Z/P:Z;
 for(let a=0;a<=Math.floor((k-1)/2);a++){
  if(j<a)C+=2n*U;
  else if(j===a)C+=U;
  else if(j<k-a)C+=U*(P+1n)/P;
  else C+=2n*U/P;
 }
 return C;
}
function verify(){
 let checks=0;
 for(const p of [3,5,7,11,13])for(let k=1;k<=6&&p**k<=100000;k++){
  const n=p**k,mod=BigInt(n);
  for(let j=0;j<k;j++){
   const H=new Map(),mul=p**j;let c=0n;
   for(let s=0;s<n;s++){
    const z=BigInt(s),key=Number(z*z%mod)*p+Math.floor(s/mul)%p;
    const a=H.get(key)||0n;c+=2n*a+1n;H.set(key,a+1n);
   }
   if(count(p,k,j)!==c)throw Error([p,k,j,c,count(p,k,j)]);
   if(j<k-1&&c<=count(p,k,k-1))throw Error('maximum digit not unique');
   const a=BigInt(p)**BigInt(j), h=(mod-BigInt(p)*a)/2n+a, l=h+(BigInt(p)-2n)*a;
   if(h*h%mod!==l*l%mod)throw Error('one digit witness');
   checks++;
  }
 }
 return checks;
}
if(verify()!==77||count(3,4,0)!==243n||count(3,4,3)!==135n)throw Error('replay');
```
