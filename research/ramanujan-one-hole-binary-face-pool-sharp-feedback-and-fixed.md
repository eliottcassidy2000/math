# A single omitted syndrome makes feedback exactly two cuts above dimension

This gives a uniform proof and extension of the [Petersen complement replay](https://github.com/eliottcassidy2000/math/blob/8685a528c56ac4d4a350dd51709283a30d277b31/research/petersen-face-pool-one-lie-complement-feedback.md). In an m-dimensional binary input space, omit one known nonzero vector u. Decide whether x=0, with one wrong report allowed and queries nonzero linear forms. For m≥3 the exact deterministic adaptive cost is **m+1** if a form has two separately faultable physical copies, and **m+2** if a form can be asked only once. For m≥4 the exact fixed once-only cost is the least n with 2^(m−1)(n+1) ≤ 2^n. For m=3 it is 6. The fixed-versus-adaptive gap therefore grows without bound even though the extra cost of forbidding a repeat is always one.

## Adaptive lower bounds

If m questions suffice, inspect the first m−1 forms on the all-zero path. A rival with at most one mismatch then has at least one legal final answer, and zero can imitate either final answer. So the kernel must exclude all rivals (and contain u by dimension), and no unit vector can be an image of a rival. But a rank-(m−1) map to m−1 output bits is onto; the preimages of each unit are rivals. This rules out m questions even with repeats.

In any m+1 question strategy the first m forms on the all-zero path must likewise have no rival of report weight at most one. Rank m is impossible because it maps at most one unit to u and all other units to rivals. The kernel is therefore exactly {0,u}; the image is an (m−1)-dimensional hyperplane with no units, which uniquely identifies the even-weight hyperplane. Now follow the path with the first m−1 answers zero and the mth answer one. Zero has spent its lie. For every i<m, both preimages of the weight-two word e_i+e_m have also spent their lie; both are rivals. A resolving last form must therefore take value 1 on both preimages of each e_i+e_m. It vanishes on u, and the listed words are a basis of the even hyperplane, so this form is uniquely the mth already-read coordinate. It cannot be fresh.

## Adaptive upper bounds

On the quotient by u, read a basis of m−1 forms followed by their sum. These m forms are distinct because m≥3. The true vector of answers has even weight, and is zero exactly at x=0. An all-zero report certifies zero; a report with at least two ones certifies a rival. On a one-hot report, both remaining hypotheses have spent their sole lie, and the indicated form c is zero exactly at zero among the survivors. Reading the separate copy of c finishes. If repeats are forbidden, choose any h with h(u)=1 and read h and h+c instead. Both are distinct and fresh, and their XOR is c(x). This replacement uses exactly one more slot.

## Fixed optimum

Restrict any fixed map to a complementary (m−1)-subspace to u. Its code must have minimum distance three, because all of its nonzero words are tested. Disjoint binary radius-one balls give 2^(m−1)(n+1) ≤ 2^n. Conversely, put k=m−1 and take the least n satisfying this inequality, with r=n−k. A binary r×n parity-check matrix with distinct nonzero columns has kernel distance at least three. Its generator columns are distinct and nonzero if the dual code also has distance at least three. To assure that condition and full rank:
- For m=4 and 5, n=6 and 7 respectively. Take all but one, or all, of the seven nonzero columns in F2^3. Every nonzero form sees at least three ones.
- For r≥4, minimality gives 2^(r−1)+1 ≤ n ≤ 2^r−1. Start with all nonzero vectors of a hyperplane except one, and three outside columns. The form defining the hyperplane sees three ones; each other nonzero form already sees at least 2^(r−2)−1≥3 inside. Enlarge to n with any further distinct columns.

Encode x modulo u by this kernel, using its generator coordinates as the queries. For the exceptional m=3, five fixed queries would omit two of the seven nonzero forms; both omissions agree at 1 on two inputs, at least one of which is a rival. That rival retains only two of its original four ones. Omitting just one form works.

## Geometry and scope

The six faces in the projective Petersen embedding have dual K6; see [Zaslavsky, §16](https://people.math.binghamton.edu/zaslav/Tpapers/petersen.pdf#page=40). The two-edge syndromes are the fifteen weight-two and fifteen weight-four even face patterns, hence m=5 with the all-six pattern u omitted. One lie costs 6 with separate complementary reports, 7 without, and 7 fixed. The [fourteen-cycle](https://github.com/eliottcassidy2000/math/blob/6804cd08b9a49f56c9eadc0ba5e662b69c844736/research/ramanujan-moore-fourteen-cycle-exact-seven-adaptive-pooled-cuts.md) has a different syndrome set: there a spare component sign already supplies one fresh repair. Here the forced late repair cannot be replaced by any single fresh linear form. The general theorem is about this one-hole linear input model, not a theorem that larger projective graphs realize it; it does not recover the invisible antipodal seam or grant these queries to an arithmetic Collatz table.

```js
const parity=x=>{let b=0;for(;x;x&=x-1)b^=1;return b;};
for(let m=3;m<=10;m++){
 const u=1<<(m-1), base=Array.from({length:m-1},(_,i)=>1<<i);
 const P=[...base,u-1];
 for(let copies=1;copies<=2;copies++)for(let x=0;x<2*u;x++)if(x!==u)
 for(let lie=0;lie<=m+2;lie++){
  let step=0,used=[];
  const read=q=>{used.push(q);return parity(q&x)^Number(++step===lie);};
  const bits=P.map(read), n=bits.reduce((a,b)=>a+b,0);
  let ans=n>=2;
  if(n===1){const q=P[bits.indexOf(1)];ans=copies===1?Boolean(read(u)^read(u^q)):Boolean(read(q));}
  if(ans!==(x!==0)||step>m+3-copies||new Set(used).size<step-(copies-1))throw Error("feedback");
 }
}
```
