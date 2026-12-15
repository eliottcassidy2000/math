# An actual-prime comparison sign first diverges at fold six

The [partial-sign mod-six screen](https://github.com/eliottcassidy2000/math/blob/afed8cf7134b4a91267d93d170c50ba633f50a06/research/gilbreath_prime_mod_six_partial_sign_screen_exact_20261215.md) supplies actual residue-matched quadruples. A stronger obstruction is possible: **two blocks of eight consecutive primes agree in ordered residues mod 60, the first six *exact* half-gaps, and every comparison sign through five folds. The sixth sign and the sixth-fold value mod 6 nevertheless differ.** This includes zero comparison signs in the common input.

```
1354901 1354931 1354937 1354939 1354943 1354949 1354957 1354981
2481461 2481491 2481497 2481499 2481503 2481509 2481517 2481601
```

Subtract the first prime in each packet. The offsets are (0,30,36,38,42,48,56,80) and (0,30,36,38,42,48,56,140); the anchors differ by a multiple of 60. With first-row half-gaps (15,3,1,2,3,4,x), the two last half-gaps are 12 and 42. For x>6, the entire array except its right boundary is fixed, and every right-boundary comparison through fold five is strictly positive in the orientation `right − left`. Here is the parametric magnitude array:

```
fold 0   15  3  1  2  3  4  x
fold 1   12  2  1  1  1  x−4
fold 2   10  1  0  0  x−5
fold 3    9  1  0  x−5
fold 4    8  1  x−5
fold 5    7  x−6
fold 6    |x−13|
```

The signed final comparison is −1 versus +29. Their signed residues agree mod 6, as required by the common signs at all prior levels; their magnitudes are 1 versus 5 mod 6. This is an actual consecutive-prime obstruction to using bounded congruence data plus one fewer row of signs to recover the final modular value. It is not itself a bad guard row, and does not rule out a constraint derived from the full prime magnitudes. Throughout the note, fold 0 is the half-gap row; fold 6 corresponds to depth 7 from the prime row, with values scaled by 1/2.

## Arbitrary late first divergence, conditional on Dickson

The same mechanism can isolate the final sign at any predetermined depth in the integer model. At half-gap fold depth t≥1, start from t+1 half-gaps `(A,m,…,m,x)` with A,x>m. For t≥2, the first fold has only two nonzero arms A−m and x−m until they meet at the final comparison; hence the apex is |x−A| and each prior comparison sign is independent of x. For t=1 the same apex formula holds directly. Take A=3m, x₋=2m, x₊=2m+mℓ with ℓ≥3. These arrays agree in prime-offset residues modulo 2mℓ and all preceding signs, yet their normalized apices are m and m(ℓ−1), distinct modulo mℓ. The common offset modulus 2mℓ can be made divisible by any requested modulus by choosing m accordingly.

These offset patterns can be made into actual consecutive-prime blocks **if Dickson's prime-tuples conjecture is assumed**. Multiply m by all primes at most t+2. Each of the two offset sets, separately, is admissible, since it uses only zero mod those primes and contains fewer residues than any other prime. For every integer hole in its finite span use a distinct prime larger than the span to force the corresponding translated value to be composite, choosing the translate by CRT. This does not force any marked offset to vanish modulo the auxiliary primes. The resulting linear forms for marked offsets are still admissible (on the new CRT progression, primes dividing its modulus divide no marked constant, and other primes see the original admissible residue pattern). Dickson gives infinitely many positive translates where all marked positions are prime and each hole is composite. Taking m divisible by all prime divisors of a chosen reference modulus ensures a common reduced anchor class can also be prescribed there by CRT, without excluding any marked offset. No unproved claim is needed for the two explicit eight-prime packets.

The conditional step is much stronger than merely applying a prime-cluster theorem: finding an unknown subset of a large bank does not preserve the exact early gaps in the construction.

## Standalone prime and sign replay

```js
const A=[1354901,1354931,1354937,1354939,1354943,1354949,1354957,1354981];
const B=[2481461,2481491,2481497,2481499,2481503,2481509,2481517,2481601];
const prime=n=>{if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;};
function run(P){
 let wanted=0;for(let p=P[0];p<=P.at(-1);p++)if(prime(p)&&p!==P[wanted++])throw Error("consecutivity");
 if(wanted!==P.length)throw Error("missing prime");
 let x=P.slice(1).map((p,i)=>(p-P[i])/2),sig=[];
 const init=x.slice();
 while(x.length>1){const d=x.slice(1).map((v,i)=>v-x[i]);sig.push(d.map(Math.sign));x=d.map(Math.abs);}
 return {init,sig,apex:x[0]};
}
const [a,b]=[run(A),run(B)];
if(!A.every((p,i)=>p%60===B[i]%60)||
 String(a.init.slice(0,6))!==String(b.init.slice(0,6))||
 JSON.stringify(a.sig.slice(0,5))!==JSON.stringify(b.sig.slice(0,5))||
 a.sig[5][0]!==-1||b.sig[5][0]!==1||a.apex!==1||b.apex!==29)throw Error("certificate");
```
