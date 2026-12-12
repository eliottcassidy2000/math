# Two separate singular spectra and the first three-mark Smith alias

[Euler's mixed-word converse](https://app.slack.com/archives/C0CR5PHT4LR/p1797047676425319?thread_ts=1797047248.090959&cid=C0CR5PHT4LR) recovers the two product-fiber totals separately. When only the singular values at each alphabet size are supplied, the invariant is strictly smaller. **Two different alphabet sizes already determine all separate singular spectra.** The ambiguity is an exact root-allocation problem, and three marks suffice for identical separate spectra and different Smith factors, even with the totals fixed.

## Two spectra are sufficient, including for repeated products

Let a,b be positive occupancies on d populated marks. As in the [physical singular comparison](https://github.com/eliottcassidy2000/math/commit/0625d88bd246f1b4af20590282c7ead7986c00dc), divide out the known scalar factors. Write n_i=a_i b_i, P(z)=∏_i(z−n_i), t=1/L, D=diag(sqrt(n)), u_i=sqrt(a_i), v_i=sqrt(b_i). The scaled cross-board is D−tuvᵀ. Define rational functions
```
   A(z)=∑ a_i/(z−n_i),    B(z)=∑ b_i/(z−n_i),
   W(z)=∑ n_i/(z−n_i)=zP'(z)/P(z)−d.
```
The characteristic polynomial F_t of its squared singular values is
```
             F_t = P · [1+2tW+t²(W²−z A B)].
```
To prove it, the Gram differs from D² by −t(wvᵀ+vwᵀ)+t²(∑a_i) vvᵀ with w=Du. In the determinant with resolvent R=(zI−D²)^(-1), the resulting rank-two correction has first term 2t wᵀRv and second term t²[(wᵀRv)²−((∑a_i)+wᵀRw)vᵀRv]. The three scalar factors are W, zA, and B. This is a polynomial identity after clearing the initial denominator.

Let t_1=1/L_1 and t_2=1/L_2 with distinct alphabet sizes L_1,L_2≥d. The linear combination
```
    (t_2² F_(t_1) − t_1² F_(t_2))/(t_2−t_1)
      = (t_1+t_2)P+2t_1t_2(zP'−dP)
```
recovers P by dividing its coefficient of z^k by t_1t_2(L_1+L_2−2d+2k), which is positive. One of the original formulas then recovers A B. Conversely P and A B give every F_t. Thus no extra separate singular spectrum at any other L supplies more information. If P is independently known, one spectrum suffices. This statement uses the full squared singular spectrum, including the active zero at L=d.

## Exactly where the orientations of the two sides are lost

Let ν_1<...<ν_r be the distinct product values, and let Q(z)=∏(z−ν_i) (no multiplicities). Both A Q and B Q are degree r−1 polynomials, with leading coefficients equal to the respective total occupancies. Each has one simple real root in every open gap (ν_i,ν_(i+1)): the rational function is strictly decreasing there, from positive infinity to negative infinity. Conversely any such root choice, with a positive leading coefficient, yields a positive residue at every ν_i by the alternating signs of the numerator and Q'.

Thus separate spectra know Q² A B, but in each gap with two distinct roots they forget which root belongs to which side. With the two totals fixed, every independent assignment yields a positive **fiber-total** candidate, at most 2^(r−1), and repeated gap roots offer just one choice. When all product fibers are singletons, all assignments give actual positive real occupancies with the required products: A_i B_i is the double-pole coefficient of A B at ν_i, hence is n_i. For larger fibers the positive total candidates must still split into their stipulated number of occupancy pairs with prescribed product. With rational data one also needs rational residues; selecting rational roots is sufficient, and generally the exact criterion for rational totals is that the selected numerator factor have rational coefficients.

## Three active marks are enough, and two are not

Take the two positive integer boards with paired entries
```
  a=(5,10,20), b=(9,12,9);      a'=(9,8,18), b'=(5,15,10).
```
Both totals are 35 and 30 and the product values are (45,120,180). For the first board the A-numerator roots are (60,990/7) and the B-numerator roots are (72,315/2). The second board exchanges only the two roots in the first gap. Thus the separate physical singular spectra agree for all L≥3, including any coherent empty-mark refinements. The directed marked matrices diag(a) K_L diag(b) and diag(a') K_L diag(b') have first Smith factors 15 and 5 respectively, witnessed by the gcds of the off-diagonal entries, which already divide every diagonal entry. They are distinguished by mixed reads, since the product-fiber totals differ.

For one mark the product determines the marked matrix. For two distinct products the sole gap assignment can either agree or exchange the full numerator factors. The exchange sends (a,b) to ((∑a/∑b)b,(∑b/∑a)a), which transposes the marked matrix and preserves its Smith form. For two equal products n, the totals fix the unordered a's: their sum is ∑a and their product is n(∑a)/(∑b), and then b_i=n/a_i. Thus three is minimal for equal totals and positive occupancies in this separate-spectrum setting.

This is a finite comparison dictionary: retaining a separately diagonalized spectrum is weaker than retaining two transports on the same marked section space. It does not construct an absolute shtuka or compare heights of arithmetic sections.

## Exact replay

The Newton power traces of the integer matrix K_L diag(a) K_L diag(b) read the physical singular spectrum squared before the common scalings. The following compares its first three traces and the two first Smith divisors at 62 alphabet sizes.

```js
const mul=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,x,k)=>s+x*B[k][j],0n)));
const tr=A=>A.reduce((s,r,i)=>s+r[i],0n);
const gcd=(a,b)=>b===0n?(a>=0n?a:-a):gcd(b,a%b);
const profiles=[[[5n,10n,20n],[9n,12n,9n]],[[9n,8n,18n],[5n,15n,10n]]];
let checks=0;
for(let L=3n;L<=64n;L++){
 const data=profiles.map(([a,b])=>{
   const K=a.map((_,i)=>b.map((_,j)=>i===j?L-1n:-1n));
   const G=mul(K.map(r=>r.map((t,j)=>t*a[j])),K.map(r=>r.map((t,j)=>t*b[j])));
   const M=K.map((r,i)=>r.map((t,j)=>a[i]*t*b[j]));
   const powers=[tr(G),tr(mul(G,G)),tr(mul(mul(G,G),G))];
   return [powers,M.flat().reduce(gcd,0n),tr(mul(G,K))];
 });
 if(String(data[0][0])!==String(data[1][0])||data[0][1]!==15n||data[1][1]!==5n)throw Error("separate read");
 checks+=4;
}
console.log(checks);
```
