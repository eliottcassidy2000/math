# Exactly which dyadic phase selectors Shiu-style runs protect

Let c be a binary color tape, with arbitrarily long constant runs of each color. Fix a starting column i. If b_i(t) is the absolute-difference parity of the adjacent color-difference tape, then b_i(t)=Σ_j binom(t+1,j)c_(i+j) over F₂. There is a one-index shift, not a difference of two successive binomial transforms. It matters when forgetting the phase.

**Exact limitation.** For a dyadic P, take any fixed nonempty subset of the P phases and XOR those phases in each consecutive block of b_i. The only selector that must be non-eventually-periodic from the constant-run hypothesis alone is the **terminal phase by itself** (the phase t≡P−1 mod P). For every other selector there is a synthetic color tape with arbitrarily long runs of both colors whose selected XOR is identically zero. In fact the construction can make all phase selectors with at least one prescribed nonterminal coefficient fail individually; it does not assert that a single tape kills every selector simultaneously. This extends the stride-two correction discussed alongside the [prime-color transfer](https://github.com/eliottcassidy2000/math/commit/f54436c9963e445f8d31c23729ca443e73ae140d).

## Proof and the mark

Work after dropping the first i colors. Write u_r(j)=c_(i+Pj+r) for the rth color lane and B for the (lower triangular) binomial transform over F₂. At phase q≤P−2, Lucas gives the sequence B(w_q), where w_q is the lane-wise XOR of u_r over submasks r of q+1. Every w_q contains a nonzero top-index lane and has an even number of lanes. At the terminal phase Lucas gives B(u_0)(j+1)=B(u_0+Eu_0)(j), with E the shift in j.

For the terminal phase alone, u_0 itself contains arbitrarily long runs of both kinds, so is not eventually periodic. B is involutive over F₂ and preserves eventual periodicity in both directions: eventual periodicity is rationality of a generating series over F₂, and B substitutes z/(1-z) and multiplies by 1/(1-z). Dropping an initial value likewise preserves the periodic/nonperiodic distinction. This proves the guarantee. On actual prime colors Shiu's theorem supplies the runs in the two reduced classes mod 4. At P=1 this keeps the needed infinitely many odd ticks in each fixed *parity* column. No eventually binary **integer** wall is obtained.

For any other selector, let θ be 0 or 1 according as it also includes the terminal phase. Write C for the nonempty linear combination of the nonterminal rows w_q in the lane variables. Its largest participating q+1 contributes its own nonzero-index lane r to C with coefficient one; smaller rows cannot use lane r. Also C vanishes when all lanes equal the same a(j), because each participating row has even cardinality. Choose any a with arbitrarily long constant runs of both colors. Give all lanes value a except lane r, where we set
```
u_r(j) = a(j) + θ (a(j)+a(j+1)).
```
Then C=θ(a+Ea) so the selected source cancels exactly, and its transform is identically zero. On the interiors of all long constant a blocks every lane still agrees, so the required two-color runs remain. This is a separate witness for each selector. In particular an XOR of all phases at P>1 can vanish; phase-free block XOR needs more actual prime arithmetic than Shiu runs alone.

## Verify the lane algebra

For a finite symbolic tape, treat lanes in neighboring blocks as formal bits. The same largest-lane construction annihilates the transform input. Replay all 270 nonterminal-including selectors at strides 2,4,8, on a marked test tape using exact Lucas XOR.

```javascript
const a=Array.from({length:40},(_,j)=>((j*j+7*j)%23)<11?1:0);
let selectors=0;
for(const P of [2,4,8])for(let mask=1;mask<(1<<P);mask++){
  if(mask===(1<<(P-1)))continue;
  selectors++;
  const theta=(mask>>(P-1))&1;
  const r=Math.floor(Math.log2(mask&((1<<(P-1))-1)))+1;
  const c=Array.from({length:P*(a.length-1)},(_,j)=>{
    const u=Math.floor(j/P);return a[u] ^ ((j%P===r)?theta*(a[u]^a[u+1]):0);
  });
  for(let j=0;j<30;j++){
    let z=0;
    for(let q=0;q<P;q++)if((mask>>q)&1){
      const n=P*j+q+1;
      for(let h=n;;h=(h-1)&n){z^=c[h];if(h===0)break;}
    }
    if(z)throw new Error([P,mask,j]);
  }
}
if(selectors!==270)throw new Error(selectors);
```
