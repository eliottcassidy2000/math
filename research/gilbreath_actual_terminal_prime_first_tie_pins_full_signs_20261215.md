# The first right-edge tie pins a terminal prime

The [full sign-and-residue alias](https://github.com/eliottcassidy2000/math/blob/4757dce1eb44884446489bf638bd779bab4864e0/research/gilbreath_full_sign_and_residue_alias_binary_tapes_20261215.md) changes multiple entries of synthetic integer tapes. If all earlier prime labels are fixed and only the last label can change, the full sign board (with ties) is much stronger. **In the 19,999 true prime prefixes ending at zero-based indices 2 through 20,000, only the prefixes ending at 5 and 11 allow any terminal change with the same exact signs.** In both exceptional cases an upward change is allowed. This is a finite census, not an eventual rigidity theorem.

## Exact one-coordinate test

On the right edge let z_0=x be the last label. The drivers A_r are the right-edge values of the preceding, fixed prefix. Each fold is z_(r+1)=|z_r−A_r|. If the strict signs before depth r are fixed, then z_(r−1) is affine in x with coefficient ±1, the product of the preceding signs. The first specified tie imposes z_(r−1)=A_(r−1), and hence fixes x exactly. No residue or outside bound is needed. Without a tie, the strict comparisons instead cut out an open interval whose endpoints come from those affine inequalities. The start condition x>previous last label can be included as one more strict inequality.

In the scan only two edges have no tie. They are the endings (2,3,5) and (2,3,5,7,11). In both all comparisons on the changing right edge are positive, and any increase preserves all signs and raises the apex by exactly the increase. Adding a multiple of 6 keeps the whole board modulo 6; the first larger prime choices with these residues are 11 and 17, respectively. They skip primes. This recovered the small exact mod-3 example while excluding this *one-coordinate*, exact-sign alteration on the other tested prefixes.

The latest first tie in the scan is at depth 61, for the prefix ending at 202183 (zero-based index 18161); the final prime examined is 224743. Do not extrapolate that depth: for each *fixed* depth bound, the [fixed-depth upper-bound sieve](https://github.com/eliottcassidy2000/math/blob/b29ae4fde6400d76abb4b8c89503f5936b6fe7a9/research/gilbreath_accidental_prime_window_ties_zero_density.md) makes the corresponding early ties a density-zero event. A right-edge signed form has a unique extreme path and coefficient ±1 on the last prime, so no chamber makes that equality structural. Its support has fixed diameter in prime indices when the depth is fixed; the sieve addresses precisely such nontrivial forms. Quantitative locking at a growing depth and changing more than one label are different questions. This also explains why [strict signs only](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_skipped_prime_strict_sign_distance_20261214.md), which deliberately drop ties, lead to a different separation problem.

## Replay

```js
const N=330000,L=20000,B=new Uint8Array(N+1),P=[];
for(let i=2;i<=N;i++)if(!B[i]){
  P.push(i);for(let j=i*i;j<=N;j+=i)B[j]=1;
}
const A=new Int32Array(L+1), noTie=[];
let max=0,worst=[];
for(let n=0;n<=L;n++){
  let x=P[n],prev=A[0],firstTie=0; A[0]=x;
  for(let r=1;r<=n;r++){
    const old=A[r]; x=Math.abs(x-prev); A[r]=x; prev=old;
    if(x===0&&!firstTie)firstTie=r;
  }
  if(n<2)continue;
  if(!firstTie)noTie.push([n,P[n]]);
  else if(firstTie>=max){
    if(firstTie>max)worst=[];
    max=firstTie;worst.push([n,P[n]]);
  }
}
console.log(P[L],noTie,max,worst);
```
