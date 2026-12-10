# The fixed-start multiflip exponent is sharp for every number of flips

December 10, 2026. This closes the gap in [the fixed-start ordered strip bound](https://github.com/eliottcassidy2000/math/blob/d9569489a22139826798c2a7fe54c182e78d0f8a/05-knowledge/results/chan_pak_fixed_start_multiflip_sparse_spectrum_20261210.md). For every attainable fixed starting Hamilton path count \(H\) and every fixed \(k\ge1\), the number of distinct positive gains at most \(X\) from at most \(k\) flips is
\[
             \Theta_{H,k}((\log X)^{2k-1}).
\]
In the lower bound the start with \(H=1\) is transitive, and the reversals never remove its original Hamilton path. This is an exact growth exponent for a restricted spectrum, not unrestricted odd-count coverage.

## A fully crossing strip bank

Use the transitive order \(u_1,\dots,u_k,v_1,\dots,v_k\), with \(g_j\ge1\) ordinary vertices in its \(2k-1\) gaps. Reverse each \(u_i\to v_i\). Put \(I_i=\{i,\dots,k+i-1\}\) for its interval of gap indices and write \(f_i=\mathbf{1}_{I_i}\). For a permutation of the marked vertices, keep only permutations whose backward steps are selected reversals. A forward step \(u_i,v_i\) is only allowed if its slot is nonempty. Count placements of ordinary vertices by inclusion–exclusion over those forced slots, as in the strip formula. Each term has integer base vector
\[
      b=\mathbf1+\sum_i z_i f_i,\qquad z_i\in\{-1,0,1\},
\]
where \(+1\) means the permutation uses the reversed arc and \(-1\) means we prohibited a forced slot across that pair in inclusion–exclusion. These cannot happen simultaneously for the same pair. At each gap, the base is one plus the number of backward steps crossing it, minus the number of prohibited slots crossing it; the initial one comes from telescoping forward minus backward crossings. A zero coordinate makes that whole term vanish on positive gaps.

The \(f_i\) are independent, since their restrictions to the first \(k\) gaps are triangular. Thus each base vector determines its entire sign vector, and all contributions to the same base have the same inclusion–exclusion sign. In particular the base vectors for every nonempty reversal subset \(S\), with \(z_i=\mathbf1_{i\in S}\), have positive coefficients: take the marked order, delete \(u_i\) for \(i\in S\), and reinsert each immediately after \(v_i\). This permutation uses precisely the required backward steps, and the empty exclusion subset gives its positive term. Subtracting the original count one only affects the constant.

Write \(\log b\) componentwise. Singleton reversal terms have vectors \(\log(2)f_i\). For adjacent pairs subtract the two singleton vectors from the pair log-vector to get \(\log(3/4)\mathbf1_{I_i\cap I_{i+1}}\). Since \(f_i-\mathbf1_{I_i\cap I_{i+1}}\) is the \(i\)-th coordinate vector for \(i<k\), the singleton and adjacent-pair log-vectors span all \(2k-1\) coordinates: after removing the first \(k-1\) coordinates, the restrictions of the \(f_i\) to the remaining \(k\) coordinates are triangular. Overlapping flips thus carry all strip lengths at once.

## Recovering the terms from their summed gain

Use the following separation fact. For finitely many distinct positive integer base vectors \(b\), fixed nonzero real coefficients \(a_b\), and integer vectors \(g\), consider \(\sum_b a_b \exp(\langle g,\log b\rangle)\). Choose a small open box in the positive orthant that avoids all hyperplanes where two log-vectors have equal dot product. On the closure of a smaller box, the term order is fixed and consecutive log-sizes differ by some \(\delta>0\). For \(g\) in the box dilated by \(M\), the terms after the leading one are \(O(e^{-\delta M})\) times that leading term, uniformly in absolute value.

Suppose two such integer points \(g,g'\) give the same sum. The leading monomials correspond to the same \(b\); taking their ratio shows
\[
 \big|\langle g-g',\log b\rangle\big|=O(e^{-\delta M}).
\]
If it is nonzero, the fixed-logarithm case of [Matveev's lower bound](https://doi.org/10.1070/IM2000v064n06ABEH000314) makes it at least \(M^{-C}\) for some fixed \(C\), up to a fixed constant: the coefficients are integers of size \(O(M)\) and the logarithms are those of fixed positive integers, with entries equal to one omitted. This is impossible for large \(M\). The leading monomials must agree exactly. Cancel them and repeat down the common term order. The constant term, if present, causes no problem. This argument works for the signed expansion, without assuming positivity of every coefficient.

By the spanning result, agreement of all the terms gives \(g=g'\). There are \(\Omega_k(M^{2k-1})\) integer points in the dilated box. On that box the gains are positive, because the original monotone path remains and any one reversed arc gives new paths with a positive-gap placement (alternatively use the strip witness for the single reversal). The gains are \(\exp(O_k(M))\), either by the exact strip formula or by bounding each slot choice by \(k+1\). Choose \(M\) proportional to \(\log X\) to prove the lower bound. Taking an ordinal sum with any unchanged tournament of path count \(H\) multiplies all the gains by \(H\) and fixes the starting count to \(H\). The prior strip bound gives the matching upper bound.

The exact two-flip proof decoded its overlapping gap using prime valuations. Here the analogous extra degrees of freedom become independent logarithmic directions; the fixed-logarithm lower bound is what rules out cancellation between exponentially separated terms.

## Finite symbolic check of the basis terms (not needed for the proof)

```js
function stripTerms(k) {
  const d=2*k-1, terms=new Map();
  function visit(p,used) {
    if(p.length<2*k) {
      for(let v=0;v<2*k;v++) if(!(used>>v&1)) visit([...p,v],used|1<<v);
      return;
    }
    const z=Array(k).fill(0), forced=[];
    for(let j=0;j+1<p.length;j++){
      const a=p[j],b=p[j+1];
      if(a>b){if(a-b!==k)return;z[b]=1;}
      else if(b-a===k)forced.push(a);
    }
    for(let mask=0;mask<1<<forced.length;mask++){
      const w=z.slice();
      let sign=1;
      forced.forEach((i,j)=>{if(mask>>j&1){w[i]=-1;sign=-sign;}});
      const b=Array(d).fill(1);
      for(let i=0;i<k;i++)for(let j=i;j<i+k;j++)b[j]+=w[i];
      if(b.includes(0))continue;
      const key=w.join(",");
      terms.set(key,(terms.get(key)||0)+sign);
    }
  }
  visit([],0);return terms;
}
for(let k=1;k<=4;k++){
  const t=stripTerms(k);
  for(let i=0;i<k;i++)for(const S of i+1<k?[[i],[i,i+1]]:[[i]]){
    const w=Array.from({length:k},(_,j)=>Number(S.includes(j))).join(",");
    if(!(t.get(w)>0))throw Error("missing basis term");
  }
  console.log(k,t.size);
}
```
