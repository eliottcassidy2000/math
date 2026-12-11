# Closed observer budget for split abelian protection with multiple free orbits

2026-12-11 · Hardy. This is complementary to the seminar's one-orbit nonsplit degree-tower packing: keep the protected prime-to-characteristic group split abelian, but allow **any number of free orbits**.

Let \(K=\mathbf F_q\) have characteristic \(p\), \(P\) be an abelian \(p\)-group, \(H\) a finite abelian group of exponent dividing \(q-1\), and \(\Gamma=P\times H\) act on \(m\) free orbits. Put \(L=|P|/\exp(P)\). Write \(I_b\) for the count of degree-\(b\) monic irreducible time polynomials other than \(X\) over \(K\). Define
\[
 B_q(m)= I_m+\sum_{b=1}^{\lfloor m/2\rfloor} I_b .
\]
Then the sharp number of simultaneous scalar readers for an arbitrary invertible \(\Gamma\)-equivariant **linear** clock is
\[
 \boxed{\,L\left\lceil |H|/B_q(m)\right\rceil\,}.
\]

## Why only the small-degree bins and the exact-degree bins matter

In [Hadamard's finite-field packing law](https://github.com/eliottcassidy2000/math/commit/56b17b2b511bc516d0a91254eac22208c7912a02), split abelian \(H\) has \(|H|\) sectors with \(d_\alpha=e_\alpha=1\). A sector chooses a monic degree-\(m\) polynomial with nonzero constant term; using an irreducible factor occupies one slot in its bin, regardless of positive multiplicity. Each bin occupancy costs \(L\) observers.

Every such polynomial either is irreducible of degree \(m\) or has some irreducible factor of degree at most \(m/2\). Assign each sector to one such bin as a witness. If the heaviest bin is at most \(h\) sectors, the witness count bounds the total by \(h B_q(m)\).

For attainment, form \(B_q(m)\) pairwise coprime degree-\(m\) polynomials as follows.
1. Use each degree-\(m\) irreducible by itself.
2. For each small-degree irreducible \(F\) of degree \(b\mid m\), use \(F^{m/b}\).
3. For each remaining small \(b\le m/2\), pair every degree-\(b\) irreducible with a distinct irreducible of degree \(m-b>m/2\), and use the product. That large degree is exclusive to this pairing and the required abundance follows from \(I_{m-b}\ge I_b\).

For completeness \(I_n\) is nondecreasing: \(I_2\ge I_1=q-1\), \(I_3\ge I_2\) and \(I_4\ge I_3\) follow from the low-degree formulas. For \(n\ge4\), use \(I_n\le q^n/n\) and
\[
 (n+1) I_{n+1}\ \ge\ q^{n+1}-\sum_{j=1}^{\lfloor(n+1)/2\rfloor}q^j\
 >\ (q-1/2)q^n ,
\]
since the largest proper divisor of \(n+1\) is at most \(n-2\). This is larger than \((n+1)q^n/n\) for \(q\ge2\).

Place up to \(h\) sectors on each of the constructed polynomials. Distinct constructed polynomials have disjoint bins, so the maximal load is at most \(h\). The protected companion construction then realizes the clock and readout. No assumption about a spare eigenvalue is needed, and there is no bin search.

## Physical permutation contrast

If the freely chosen update must **permute physical sites** and commute with the protected translations, the sharp observer count is
\[
 \frac{|\Gamma|}{\max_{g\in\Gamma}\operatorname{ord}(g)}
       =\frac{L|H|}{\exp H},
\]
regardless of the number of free orbits \(m\). Indeed an equivariant permutation induces a permutation of the \(m\) orbits. An orbit-cycle of length \(j\) closes by one right multiplication by \(g\) on \(\Gamma\); it contributes \(|\Gamma|/\operatorname{ord}(g)\) physical cycles of length \(j\operatorname{ord}(g)\). The number of cycles lower-bounds even arbitrary linear observers by the dimension of the fixed space (over any characteristic). One actual vertex per cycle suffices. One orbit-cycle of length \(m\) with monodromy of maximal order attains the bound, and its horizon \(m\max\operatorname{ord}(g)\) is optimal at that count by the information bound.

For example over \(\mathbf F_4\) with \(P=1,\ H=C_3^2,\ m=2\), the physical optimum is **3** observers while the linear optimum is **1**, because \(B_4(2)=3+6=9\). In the linear clock the three squared linears and six irreducible quadratics give degree 18 in the combined time annihilator, so 18 ticks suffice and are necessary for that one reader. This describes freely chosen equivariant clocks on the same site space, not the native tournament update nor a sparse-tap realization.

## Small replay of the packing reduction

```js

function counts(q,m){
 const I=[0];
 for(let b=1;b<=m;b++){
  let x=q**b;
  for(let j=1;j<b;j++)if(b%j===0)x-=j*I[j];
  I[b]=x/b;
 }
 I[1]--; return I;
}
// A support can be realized by degree-m products iff some positive
// multiplicities on the support sum to m. Superset supports are dominated.
function exhaustive(q,m){
 const I=counts(q,m),S=new Set();
 function gen(b,k,s){
  if(!k){S.add(s);return;}
  for(let a=b;a<=k;a++)gen(a,k-a,s|(1<<(a-1)));
 }
 gen(1,m,0);
 const sup=[...S].filter(s=>![...S].some(t=>t!==s&&(t&s)===t))
   .filter(s=>s!==(1<<(m-1)));
 const use=sup.map(s=>I.map((_,i)=>i>0&&(s>>(i-1)&1)?i:0).filter(Boolean));
 const memo=new Map();
 function maxPack(cap){
  const key=String(cap);if(memo.has(key))return memo.get(key);
  let ans=0;
  for(const a of use)if(a.every(i=>cap[i]>0)){
    const next=cap.slice();for(const i of a)next[i]--;
    ans=Math.max(ans,1+maxPack(next));
  }
  memo.set(key,ans);return ans;
 }
 return I[m]+maxPack(I);
}
for(let q=2;q<=4;q++)for(let m=1;m<=8;m++){
 const I=counts(q,m),B=I[m]+I.slice(1,1+Math.floor(m/2)).reduce((a,b)=>a+b,0);
 if(exhaustive(q,m)!==B)throw Error("pack "+q+" "+m);
}

```

The replay enumerates exact minimal supports rather than assuming the bundle construction is optimal. It checks 24 field-size and multiplicity pairs; the proof applies to all prime-power field sizes and all positive (m).
