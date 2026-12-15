# High-residue rank and the XOR budget outside the ribbons

At width 4096, a sufficiently late hypothetical first failure of the actual odd-prime half-gap wall requires **37,214,919** odd cells in its full terminal collar if the final height is even, or **37,210,823** if odd. This strengthens the [all-age two-motif bound](https://github.com/eliottcassidy2000/math/blob/438566350e417928913ae27dfd55de937d0cc194/research/gilbreath-all-4096-ages-motif-and-ribbon-mass.md), on the same cells and with unchanged cutoff 17,043,456. It is not an exclusion of a first failure.

## The high part loses at most one direction, jointly

Use the same corrected terminal word and coordinate (x=Pq+u), with (n=Ph+n_0) its largest address. At row zero, the unfolded corrected polynomial has full column rank P on the anchored block sample. For (u>n_0), put (v_u=(b_{Pv+u})_{0\le v<h}), using only corrected terminal coordinates here. Then its unfolded column is
```
U_u = T v_u + alpha_u B_h,
T(q,v) = binom(q,v) binom(q-v-1,h-v-1) mod 2,
B_h(q) = binom(q,h) mod 2.
```
Indeed the borrow term of an impulse at (Pv+j_0) is supported only at (u=j_0). If (u>n_0), that term has upper width (h-v-1). For a nonborrow term to survive in these high columns, its source must have (j_0\le n_0): if (n_0<j_0<u), the lower second binomial exceeds its upper argument: with (d=j_0-n_0>0), the lower bottom is (P-d), whereas the upper (u-j_0-1\le P-j_0-2<P-d). In the surviving case the upper product factors as
`binom(q,v) binom(q-v,h-v)=binom(q,h) binom(h,v)`.
The low factors and marked data only change the scalar. This works also for negative q using generalized binomials.

It follows that the **entire** bank of high vectors has a kernel of dimension at most one, since every relation among them maps the same independent unfolded columns into the single line spanned by (B_h). Thus at most one among any disjoint high intervals can be rank-deficient, and that one loses at most one. This is stronger than granting one free omission per interval.

## Charge disjoint triangles first, then XOR triples

Let (K=1+(s\bmod P)), (C=P-K). Keep the two original full-rank triangles, widths K at row 0 and C at row K, both at residue 0. In the high range [K,P) at row 0 take up to two consecutive intervals of widths (w_1=\min(K,C)), (w_2=\min(K,C-w_1)), omitting an empty interval. Make the usual shrinking triangle within each. Since each width is at most K, no high triangle reaches row K, and neither can meet the early low triangle. Each high interval evolves by ordinary XOR within the same high addresses. Let B(w) be the [rank-w weight bound](https://github.com/eliottcassidy2000/math/blob/46aed45bffaccefa6c69c2fd199d5ec5274586c7/research/gilbreath-collar-rank-steinhaus-basis-mass-ten-ninths.md); for rank w−1 the corresponding lower bound D(w) replaces (w^2) by (w(w-1)) and subtracts (2n-2) from the even-size formula, where n is the largest even integer ≤w. This follows by restricting to the first n columns, which drops rank by at most w−n, and charging one fewer tape at the common floor. Pay all the triangle masses, minus the largest (B(w_i)-D(w_i)).

All remaining slots are occupied by the two-motif result. Write excess = number of odd cells in a corrected slot minus one. Retain a triple ((e,u),(e,u+1),(e+1,u)) only if all three slots are outside the selected triangles, (u<P-1), and (u\ne (s-e)\bmod P). These exclusions remove wrap and the single ragged-block seam. For every retained triple both parents and the child have the same high-address range, so the parity of the child's multiplicity is the XOR of the parent multiplicities. If all three multiplicities were one this would fail. Each slot lies in at most three retained triples. Thus T such triples force `ceil(T/3)` more odd cells **outside** the charged triangles. The parity correction costs at most `eps*P` overall.

Archive transfers: [Plotkin digit-degree coding](https://github.com/eliottcassidy2000/math/commit/fc13beb056250016c9307348a367fbf45060d47f) distinguishes a shared direction from independent physical positions; [Ferrers splitting lines](https://github.com/eliottcassidy2000/math/commit/ae4e2ec9af10d3b81e886074413d53d1af2cfe88) motivate the disjoint triangle/remaining slots accounting; the [one-error K4 observer](https://github.com/eliottcassidy2000/math/blob/bfcd47a19e9ba712bb37efe30e1ea91d3962f7a0/research/tetrahedral-all-lie-adaptive-lower-three-candidates.md) motivates charging the three live XOR observations only after keeping the missing fourth direction separate. These are transfers of proof moves, not new assumptions about primes.

## Exact integer replay

```js
const P=4096;
function B(w,d=0){
  const n=w-w%2;
  return n<12?w*(w-d):Math.max(w*(w-d),2*n*n-13*n/2+3-d*(2*n-2));
}
function score(k){
  const c=P-k, banks=[[0,0,k],[k,0,c]], widths=[];
  let r=c,u=k;
  for(let i=0;i<2&&r;i++){
    const w=Math.min(k,r); widths.push(w);banks.push([0,u,w]);u+=w;r-=w;
  }
  const surplus=banks.reduce((s,[,,w])=>s+B(w)-w*(w+1)/2,0)
    -Math.max(0,...widths.map(w=>B(w)-B(w,1)));
  let T=0;
  for(let e=0;e<P-1;e++){
    const seam=(k+P-1-e)%P, g=[];
    if(seam<P-1)g.push([seam,seam+1]);
    for(const [i,u,w] of banks){
      if(i<=e&&e<i+w)g.push([Math.max(0,u-1),Math.min(P-1,u+w-e+i)]);
      if(i<=e+1&&e+1<i+w)g.push([u,Math.min(P-1,u+w-e+i-1)]);
    }
    g.sort((a,b)=>a[0]-b[0]);
    let z=0,j=0;
    for(const [l,h] of g){if(h<=j)continue;z+=h-Math.max(l,j);j=h;}
    T+=P-1-z;
  }
  return [P*P+surplus+Math.ceil(T/3),k,T,surplus];
}
let best=[Infinity];
for(let k=1;k<=P;k++){const t=score(k);if(t[0]<best[0])best=t;}
if(best.join()!=="37214919,2729,11169789,16714440")throw Error(best);
console.log(best[0],best[0]-P);
```
