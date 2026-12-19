# All 256 elementary rules: the three-cell fair-trace test and the affine single-seed wall

The [official Rule 30 prizes](https://rule30prize.org/) concern the center column from **one** nonzero cell: eventual periodicity, limiting frequency, and computation. This note starts an exact comparison across all elementary Wolfram rules. Its main separation is between fresh random boundary information and the deterministic single-seed orbit. In particular it proves neither the nonperiodicity nor the frequency claim for that orbit.

## Every elementary rule: three random-input readings suffice to classify the infinite fair trace

Let the time-zero line be i.i.d. fair bits. Read only the fixed center at times \(0,1,\ldots\). Among the 256 elementary rules, exactly **28** have an i.i.d. fair center trace. They are precisely the rules permutive in the left argument or in the right argument. Here permutive means flipping that input bit flips the output for every choice of the other two bits.

For a left-permutive rule, the center at time \(t\) is a permutation of the initial bit at \(-t\) with every other time-zero bit fixed. Indeed, the sole path from that extremal input to the center takes a left input at every step. All earlier center outputs omit that new bit. Independence follows successively by conditioning on all other input bits, or by induction on the temporal prefix. Reflect for a right-permutive rule. There are 16 left-permutive rules, 16 right-permutive rules, and 4 in the intersection (check the free truth-table entries). This includes Rule 30, Rule 90 and Rule 150.

For the converse, independence of the first two outputs means that, for each fixed center bit at time zero, exactly two of the four neighbor configurations give output one. Hence exactly \(\binom42^2=36\) rules pass the two-output check. The eight extras are \(29,46,71,116,139,184,209,226\). They all fail the three-output check on the 32 possible five-cell inputs:

| Rule(s) | Counts for chronological words 000 through 111 |
|---|---|
| 29, 71 | 8, 0, 6, 2, 2, 6, 0, 8 |
| 46, 116 | 4, 4, 2, 6, 6, 2, 8, 0 |
| 139, 209 | 0, 8, 2, 6, 6, 2, 4, 4 |
| 184, 226 | 4, 4, 6, 2, 2, 6, 4, 4 |

Uniformity would give eight counts of 4. The test depth is sharp: the extra eight pass at depth one and fail at depth two. No extrapolation of a finite statistical test is used for the surviving rules; their complete independence follows from the extremal-path argument.

## All affine elementary rules: the single-seed center is eventually period at most two

Take an affine rule \(f(L,C,R)=h+aL+bC+dR\) over F2. Subtract the deterministic uniform background \(\eta_0=0,\ \eta_{t+1}=h+(a+b+d)\eta_t\). From a single 1, the remaining perturbation on row \(t\) is the coefficient tape of
\[
 (az^{-1}+b+dz)^t
   =\prod_{j:\ t_j=1}(az^{-2^j}+b+dz^{2^j}).
\]
The center coefficient is \(b^t\) (with \(0^0=1\)): a nonzero selected exponent of largest absolute size cannot be canceled by all smaller binary sizes together. Consequently the original center is \(\eta_t+b^t\). The uniform background is fixed or alternates after at most one step. This proves eventual period at most two for every affine elementary rule, including both Rule 90 and Rule 150, although both have perfectly independent fair center traces under fair independent initial inputs. It also explains why a random-input trace theorem must not be used as evidence of a single-seed Rule 30 frequency theorem without a transfer.

The product has a \(p\)-ary analogue for an additive nearest-neighbor rule over Fp: if \(t=\sum t_jp^j\), its single-seed center equals the product of the center coefficients of \((az^{-1}+b+dz)^{t_j}\) for the individual base-p digits. The exponents at each digit lie in \([-(p-1),p-1]\); a largest nonzero digit still cannot be canceled below it. If \(K<p\) of the \(p\) digit coefficients are nonzero, only \(K^m\) of the first \(p^m\) center perturbations are nonzero, hence their natural density is zero. This is an additive comparison, not an odd-prime quotient of the Gilbreath absolute-difference rule.

## Where Gilbreath and the tournament tower attach

For **integer** adjacent absolute differences, \(|x-y|\equiv x+y\bmod2\). Reindexing the resulting one-sided Pascal row by its two-step light-cone coordinates gives Rule 90. If the entering parities are independent fair bits, the right-edge parity update is triangular with a fresh binary coordinate, just like the extremal path above. For actual prime gaps the input is not an independent fair tape, and parity discards the integer magnitude needed for the leading-one claim. The [intrinsic odd tournament tower](https://github.com/eliottcassidy2000/math/blob/dbb31b6cb145310355dc126e2c695b99e7844b1f/05-knowledge/results/rule30_intrinsic_odd_tournament_tower_eight_tiles_20261211.md) also keeps this distinction: exact storage and symmetry of rows do not certify the statistics of one distinguished arc as the tower grows.

As a finite orientation check, the 256 elementary rules produce 35 distinct single-seed center words at length 512. Rule 30's word is shared only by Rule 86, its spatial reflection. This is a finite fingerprint, not a classification of infinite center columns. Reflection preserves the prescribed seed; simultaneous color conjugation generally changes the seed and background, so it is not an allowed identification for this lookup.

## Reproducible truth-table census

```js
const rules=Array.from({length:256},(_,i)=>i);
const perm=(r,b)=>[0,1,2,3,4,5,6,7].every(i=>((r>>i)^(r>>(i^b)))&1);
function counts(r,t){
 const h=new Uint32Array(1<<(t+1));
 for(let w=0;w<1<<(2*t+1);w++){
  let a=Array.from({length:2*t+1},(_,i)=>w>>i&1),z=a[t];
  for(let d=1;d<=t;d++){
   a=a.slice(0,-2).map((v,i)=>r>>(4*v+2*a[i+1]+a[i+2])&1);
   z=2*z+a[t-d];
  }
  h[z]++;
 }
 return h
}
const two=rules.filter(r=>counts(r,1).every(v=>v===2));
const three=rules.filter(r=>counts(r,2).every(v=>v===4));
if(two.length!==36||three.length!==28||three.join()!==rules.filter(r=>perm(r,1)||perm(r,4)).join())
 throw Error('trace');
if(two.filter(r=>!three.includes(r)).join()!=='29,46,71,116,139,184,209,226')throw Error('exceptions');

function seed(r,T){
 const a=new Uint8Array(2*T+3),b=new Uint8Array(2*T+3);
 let A=a,B=b,c=T+1,bg=0,s='1';A[c]=1;
 for(let t=1;t<T;t++){
  A[c-t-1]=A[c-t]=A[c+t]=A[c+t+1]=bg;
  for(let j=c-t;j<=c+t;j++)B[j]=r>>(4*A[j-1]+2*A[j]+A[j+1])&1;
  s+=B[c];[A,B]=[B,A];bg=r>>(7*bg)&1;
 }
 return s
}
const atlas=rules.map(r=>seed(r,512));
if(new Set(atlas).size!==35||rules.filter(r=>atlas[r]===atlas[30]).join()!=='30,86')
 throw Error('single-seed fingerprints');
```
