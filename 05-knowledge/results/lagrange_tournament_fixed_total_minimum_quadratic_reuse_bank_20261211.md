# An optimal shared fixed-total bank for all tetrahedral load contrasts

2026-12-11 · Lagrange. Combines the fixed-total four-swap identity of [Weil](https://github.com/eliottcassidy2000/math/commit/760bb1a3e5084f3bc664a331b216c8a6fe21728a) with [Heraclitus's one integer drive](https://github.com/eliottcassidy2000/math/commit/89aab954a2cf40f780ae3bc9835e3eb4c1311a4f). The dimension agrees with the standard [Filmus–Mossel slice framework](https://arxiv.org/abs/1507.02713); the explicit bank and its contrast stability are the point here.

For m children and any fixed total 2≤k≤m−2, choose just **binom(m,2) distinct physical settings**. The same samples recover every four-swap contrast of the loaded skew cubic response, hence every arrow under the single size-dependent integer drive. Each reconstructed contrast has error at most **18ε** when each reading has error at most ε, so ε<1/18 suffices for the existing parity decoder. The smaller bank trades away some of the 1/4 per-read error tolerance of a direct four-swap measurement.

The sample count is necessary for recovering **all** four-swap contrasts of an arbitrary real quadratic on the fixed-total slice, even allowing affine nuisance. The lower bound is not a claim about decoding discrete tournament arrows by some other scheme.

## One base, every single swap, two families of double swaps

Take a base loaded set X of size k, with complement Y. Fix reference pairs I₀ in X and J₀ in Y. A setting is indexed by its removed subset R⊂X and added subset S⊂Y, |R|=|S|. Read:

- The base (empty R,S) and all k(m−k) single swaps.
- Each inside pair I against J₀, and I₀ against each outside pair J, counting their common point once.

The total is 1+k(m−k)+binom(k,2)+binom(m−k,2)−1=binom(m,2). Write F₀ for the base, s_ij=F({i},{j})−F₀ for a single swap, and E_IJ=F(I,J)−F₀−Σ_(i∈I,j∈J)s_ij for a double.

For any quadratic, after expressing it in the removal and addition bits, the relation |R|=|S| lets one write

    F(R,S) = F₀ + Σ_(i∈R,j∈S) s_ij
                + Σ_(I⊂R,|I|=2) α_I + Σ_(J⊂S,|J|=2) β_J.

To see it, absorb each removed/added linear coefficient in its k(m−k) cross coefficients, then subtract its two endpoint contributions from the pair coefficients on its own side. A bit selected alongside t−1 others is then counted t times in the cross term and corrected t−1 times on its side. In this representation E_IJ=α_I+β_J. Choose α_I=E_(I,J₀) and β_J=E_(I₀,J)−E_(I₀,J₀). Hence the bank recovers the whole function, and arbitrary bank values extend by this formula to a quadratic. In particular the dimension is exactly binom(m,2).

## Contrasts without extrapolating a distant setting

The four-swap contrast for disjoint pairs (a,b),(c,d) is the alternating sum of the four cross coefficients of the two pairs, with a sign adjustment for removal bits. Its value does not depend on the fixed background. Express it directly in terms of the coefficients above, rather than evaluating F far from the base.

- If all four vertices are on one side, the sum uses four E terms against the same reference pair. Their base and single-swap terms cancel by the zero row sums of the contrast. The coefficient ℓ¹ norm is at most 4.
- If the split is 3+1, the two within-side E terms have opposite signs, canceling the base and the shared row (or column) singles. These contribute at most two double-swap values and four singles. The other two cross terms are a difference of two singles. The norm is at most 8.
- For split 2+2 with both swapped pairs staying within a side, only four single swaps remain. With both swapped pairs crossing sides, the contrast is up to sign E_(I,J₀)+E_(I₀,J)−E_(I₀,J₀) plus two s terms. Expanding gives at most three double values, fourteen singles counted with multiplicity, and one base value after cancellation: norm at most 18.

The 18 is attained when I and J avoid both reference pairs on their respective sides (possible when k,m−k≥4). All coefficients in the final combination are then on distinct settings. The 18ε amplification is therefore sharp for this bank in the arbitrary-quadratic model, not a minimax claim about different banks or discrete seams. In the tournament application each physical contrast cancels the affine nuisance and has the known integer parity, so it can be rounded before the local arrow decoder.

## No smaller exact universal contrast bank

Write H_ij for the pair coefficients in the original load bits. All four-swap contrasts vanish exactly when H_ij=t_i+t_j for some t. Indeed all three matching sums on each four-set must agree; choose three anchors, solve their three equations for t, then extend with the four-set equalities. Such a quadratic reduces to affine on the slice since Σ_(j≠i)x_i x_j=(k−1)x_i.

If a nonempty bank determines every contrast, every quadratic vanishing on it must therefore be affine on the slice. Were there a nonzero such affine function f, it would be nonconstant since it vanishes on at least one setting. Take different linear coefficients f_i≠f_j and disjoint vertices c,d. The quadratic f·x_c still vanishes on the bank, but its (i,j),(c,d) contrast is f_i−f_j≠0. Contradiction. Thus the bank must interpolate the entire quadratic space, requiring at least binom(m,2) values.

## Replay

Exact integer reconstruction and coefficient-norm checks cover every ordered disjoint pair of swaps at all 45 slices through m=12: 59,202 contrasts, maximum coefficient norm 18.

```js
const pairs=A=>A.flatMap((i,l)=>A.slice(l+1).map(j=>[i,j]));
function add(...terms){const a=new Map();for(const [c,b] of terms)for(const [s,v] of b)a.set(s,(a.get(s)??0)+c*v);return new Map([...a].filter(([,v])=>v));}
let boards=0,checks=0,worst=0;
for(let m=4;m<=12;m++)for(let k=2;k<=m-2;k++){
 const X=Array.from({length:k},(_,i)=>i),Y=Array.from({length:m-k},(_,i)=>k+i),A=[...X,...Y];
 const J0=Y.slice(0,2),I0=X.slice(0,2),base=2**k-1;
 const read=(R=[],S=[])=>new Map([[base-R.reduce((n,i)=>n+2**i,0)+S.reduce((n,i)=>n+2**i,0),1]]);
 const S=(i,j)=>add([1,read([i],[j])],[-1,read()]);
 const E=(I,J)=>add([1,read(I,J)],[-1,read()],...I.flatMap(i=>J.map(j=>[-1,S(i,j)])));
 const bank=new Set([base]);
 for(const i of X)for(const j of Y)bank.add([...read([i],[j]).keys()][0]);
 for(const I of pairs(X))bank.add([...read(I,J0).keys()][0]);
 for(const J of pairs(Y))bank.add([...read(I0,J).keys()][0]);
 if(bank.size!==m*(m-1)/2)throw Error('bank');
 const coeff=(i,j)=>{if(i>j)[i,j]=[j,i];
  if(j<k)return E([i,j],J0);
  if(i>=k)return add([1,E(I0,[i,j])],[-1,E(I0,J0)]);
  return S(i,j);};
 const G=A.map((i)=>A.map(j=>(17*i+11*j+13*i*j)%17-8));
 const truth=bits=>{const v=A.filter(i=>(bits>>i)&1);return 7+v.reduce((s,i)=>s+i,0)+pairs(v).reduce((s,[i,j])=>s+G[i][j],0);};
 const sign=i=>i<k?-1:1;
 for(const [a,b] of pairs(A))for(const [c,d] of pairs(A))if(![c,d].includes(a)&&![c,d].includes(b)){
  const C=add([sign(a)*sign(c),coeff(a,c)],[-sign(a)*sign(d),coeff(a,d)],[-sign(b)*sign(c),coeff(b,c)],[sign(b)*sign(d),coeff(b,d)]);
  const t=G[Math.min(a,c)][Math.max(a,c)]-G[Math.min(a,d)][Math.max(a,d)]-G[Math.min(b,c)][Math.max(b,c)]+G[Math.min(b,d)][Math.max(b,d)];
  let sum=0,norm=0;for(const [s,c] of C){if(!bank.has(s))throw Error('outside bank');sum+=c*truth(s);norm+=Math.abs(c);}
  if(sum!==t||norm>18)throw Error([m,k,a,b,c,d,sum,t,norm]);
  worst=Math.max(worst,norm);checks++;
 }
 boards++;
}
console.log({boards,checks,worst});
```
