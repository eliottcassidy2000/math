# Exact local prime palette of the optimal geometric fold codebook

[Cauchy's optimal geometric codebook](https://github.com/eliottcassidy2000/math/blob/46ad88fc1b9495093fd86e2fc8345f904b7dd42f/research/gilbreath_fixed_tail_complete_sign_codebook_minimum_seed_span_20261214.md) uses r≥2, scale K≥2, left seeds x_t=1+Kt for 0≤t<2^r, and fixed right gaps g_i=K2^(r−1−i)3^i. The integer optimum does not have to be enlarged by **every** small prime to obtain an admissible prime family.

**Theorem.** In this exact geometric construction, every sign word has an admissible prime-offset pattern if and only if K is divisible by
```
3 · ∏ { p : 5 ≤ p ≤ r+2, ord_p(3/2)=p−1 }.
```
Prime-offset admissibility is unconditional. Conditional on Dickson, if the divisibility holds then all words occur on actual consecutive prime blocks, with a common prime-label vector modulo 2K. If a required prime is missing, some word of this construction cannot occur on arbitrarily large actual primes. No lower bound is claimed for nonlinear right tapes or other optimal banks.

## Proof

Write g₀=K2^(r−1). For each left seed x, the desired prime offsets from the first prime consist of zero and the r+1 successive suffix offsets. At p≥5 with p∤K, the latter are
```
2x−4g₀+4g₀ (3/2)^j,     0≤j≤r.
```
The affine change is invertible. The suffix misses at least one field element (the value at zero of the geometric parameter). It misses exactly one iff the ratio is primitive and the progression has at least p−1 terms, equivalently p≤r+2. Then the first prime's offset 0 fills that hole iff x≡2g₀ (mod p). The seeds run through every residue because K is a unit and p≤r+2≤2^r. Thus exactly those primitive-root primes must divide K.

At p=3, if 3∤K the suffix has exactly two distinct classes, 2x and 2(x+g₀), and the added zero obstructs exactly x≡g₀ (mod 3). These seed residues all occur, so 3 is required. At p odd dividing K there are only two classes, leaving a safe residue. At 2 all offsets are even. This covers every prime.

For actual prime realization choose the same base −1 mod 2K for each word; all offsets are 0 or 2 mod 2K. As in the [one-period carry construction](https://github.com/eliottcassidy2000/math/blob/cd1ee960f51fae0679b1cd4a1976a6a9196398ce/research/gilbreath_delayed_carry_depth_nine_exact_one_period_20261214.md), cover each unwanted position by a different prime greater than the span and use CRT. The named forms stay admissible and Dickson gives the conditional consecutive-prime codebook. In particular at depth three only 3 is required (ratio 3/2 has order two at 5); at depth nine the required product is 3·7·11=231. The integer optimum can therefore be used unchanged whenever the chosen modulus already contains the palette and is at least two.

The useful change of perspective is the affine geometric suffix: ordinary upper counting only knows the number of offsets; the order of one multiplier tells exactly whether a prime can lose its *last* available residue. Compare the [curried Zeckendorf boundary](https://github.com/eliottcassidy2000/math/blob/16f44f7a8105bae15ecd1733988075a3006ffb59/05-knowledge/results/curried_euler_zeckendorf_seam_20261209.md) for separating the local word from its boundary value, the [Berggren octahedral forks](https://github.com/eliottcassidy2000/math/blob/32332c0588dddf9367cff23efc4091dbc4b72604/05-knowledge/results/prime_cycle_surfaces_20261207/OCTAHEDRAL-FORKS.md) for local multiplier collisions, and [the mixed 7-by-13 clock](https://github.com/eliottcassidy2000/math/blob/b5786ede289ecf3551519b4a5396c691bd9971d5/01-canon/theorems/THM-2771-joint-c7-c13-right-wing-mixed-spectrum-and-commuting-square-no-go.md) for distinguishing a full local period from a projection.

## Replay

The following checks 396,880 word/prime cases against direct offset coverage.
```js
function prime(n){for(let a=2;a*a<=n;a++)if(n%a===0)return false;return n>=2}
function ord(p){let r=1,n=0;do{r=r*3*((p+1)/2)%p;n++}while(r!==1);return n}
let z=0;for(let d=2;d<=10;d++)for(let K=2;K<=42;K++)for(let t=0;t<2**d;t++){
 let x=1+K*t,g=K*2**(d-1),off=[0,2*x];
 for(let j=0;j<d;j++)off.push(off.at(-1)+2*K*2**(d-1-j)*3**j);
 for(let p=2;p<=d+2;p++)if(prime(p)){
 const bad=new Set(off.map(x=>x%p)).size===p;
 const expected=p===3?K%3!==0&&(x-g)%3===0:p>3&&K%p!==0&&ord(p)===p-1&&d>=p-2&&(x-2*g)%p===0;
 if(bad!==expected)throw Error(JSON.stringify({d,K,t,p,bad,expected}));
 z++;
 }
}
console.log(z);
```
