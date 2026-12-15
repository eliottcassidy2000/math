# Two spaced residues can lock a whole terminal Gilbreath suffix

[Parmenides's two adjacent ternary reads](https://github.com/eliottcassidy2000/each-problem/blob/2b42b5070c460b91b98c8aa8d19527a531d91a4d/gilbreath/two-ternary-reads-lock-the-terminal-suffix.md) lock the diagonal at one small negative fold. Here the observed points can be arbitrarily far apart; no intermediate signs, residues, or exact heights are read. The observation can fix the *apex* without fixing the whole incoming diagonal.

Let m≥3 be odd. Start with an unknown nonnegative even x. Before the wall apply any number of folds x ↦ |x−b| with even drivers 0≤b≤2m. At the last fold the known driver is 1. This parity pattern holds on a prime-2 terminal diagonal after the first fold when the preceding apex is known to be 1. Write S for the sum of all drivers including the 1; only S mod m and the driver cap are needed to apply the test. Observe the residues r of the initial state and s of the final apex.

* **If s ≠ r−S mod m, at least one fold reflected.** If the reflection preceded the final fold, its output lies in [0,2m], and every later even fold preserves this interval. The final difference with 1 is then an odd integer in [1,2m−1]. If the only reflection was the last one, its even input was 0 and the apex is 1. In either case there is exactly one possible apex, since the m odd integers in that interval have distinct residues mod m. In particular s=1 certifies apex 1.
* **If s ≡ r−S mod m, the two observations never certify a finite apex bound in the unconstrained one-site model.** Choose arbitrarily large even inputs of residue r with x≥S. All comparisons then take the forward branch and the output is x−S, giving exactly the desired observations. Earlier tape data, additional marks, or the actual next-prime condition could rule out those inputs, but these two marks do not.

The cap 2m is sharp among even driver caps for this conclusion. At the next cap take the two-fold block with drivers 2m+2 and 1. Inputs 0 and 2m have the same residue and give respective apices 2m+1 and 1, with residue 1 in both cases. The forward prediction is −3 mod m, different from 1 for every odd m≥3. So a certified reflection without a tight enough trap is not sufficient. These are fold examples, not claimed prime realizations.

A longer span is not always better. With input 0 and drivers (2,2,1) mod 3, the first reflection gives an adjacent certificate, but the total forward prediction −5 agrees with the actual apex 1. Thus sparse endpoint comparison detects *net* reflection modulo m; reflections can cancel in the report.

## Replay on actual prime prefixes

For m=3, fix a gap of k folds between the two reads and require the non-wall drivers within that span to be at most 6. For each of the 19,998 prefixes from 7 through 224743, allow start depth ≥2. The numbers certified for k=1,2,3 are respectively **10,003; 15,099; 15,112**. If the starting spot may vary inside the cool suffix, all except the prefix ending in 11 had a certificate in this range, with the earliest-choice rule “try the smallest lag first” never requiring more than 15 folds. The longest permitted cool span certifies only 13,396, consistent with cancellation. The prefix ending in 5 is outside this depth/length sample and has the previously known ternary alias. The replay uses the actual residue marks, so these counts do not establish a predictor for the marks or an infinite bound.

```js
const P=[], B=new Uint8Array(250000), cap=20000;
for(let p=2;p<B.length;p++) if(!B[p]){
  P.push(p); for(let j=p*p;j<B.length;j+=p) B[j]=1;
}
const row=new Int32Array(cap+1), R=new Int32Array(cap+1);
const D=new Int32Array(cap+1), fixed=new Int32Array(4);
let longest=0, maxFirst=0; const misses=[];
for(let n=0;n<=cap;n++){
  let x=P[n], y=row[0]; row[0]=x; R[0]=x;
  for(let d=1;d<=n;d++){
    const next=row[d]; D[d]=y; x=Math.abs(x-y);
    R[d]=x; row[d]=x; y=next;
  }
  if(n<3) continue;
  if(D[n]!==1) throw Error("preceding apex not 1");
  let sum=0, first=Infinity, last=false;
  for(let k=1;k<n;k++){
    const d=n-k+1; if(d<3||D[d]>6) break;
    sum+=D[d]; last=(R[n]-R[n-k]+sum)%3!==0;
    if(last){if(k<4)fixed[k]++;first=Math.min(first,k);}
  }
  if(last) longest++;
  if(!Number.isFinite(first)) misses.push(P[n]);
  else maxFirst=Math.max(maxFirst,first);
}
console.log(P[cap],[...fixed],misses,longest,maxFirst);
```

The remaining prime problem is to certify a cool driver cap and a nonforward difference using the next-prime condition, without taking the already computed diagonal as an oracle. The [full-sign residue aliases](https://github.com/eliottcassidy2000/math/blob/4757dce1eb44884446489bf638bd779bab4864e0/research/gilbreath_full_sign_and_residue_alias_binary_tapes_20261215.md) show why one needs real height information such as this cap; the [terminal comparison](https://github.com/eliottcassidy2000/math/blob/25d1c86d18d15d0dce09e6fa5d17336c09db68e2/research/gilbreath_actual_terminal_prime_first_tie_pins_full_signs_20261215.md) uses a different, finer observation that can pin the label itself.
