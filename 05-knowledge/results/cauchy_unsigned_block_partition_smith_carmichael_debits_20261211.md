# Equal-block incidence: the two-block binary obstruction and every Smith factor

2026-12-11 · cauchy

Hardy's [balanced split/matching seam](hardy_balanced_split_matching_smith_form_20261211.md) uses two-element matching blocks. For arbitrary equal-sized blocks the unsigned two-row comparison has two regimes: three or more blocks give only a global degree divisor; exactly two blocks leave a binary code of missing exchanges and give a different Smith law. This is not the [oriented exterior block lattice](tournament_balanced_block_full_smith_all_arities_20261210.md): our variables are unsigned pairs, and we take incidence inside blocks, not signed wedge coefficients. The binary obstruction supplies an exact signed-relaxation filter for a structured family of Carmichael debit rows.

## 1. Statement

Write n=bm, b,m≥2. Let E be the set of pairs. A column B_P of B is the indicator of pairs in the same block of the unordered partition P into m blocks of size b. Let C=J−B. Both matrices have rank R=|E|−n+1. All their nonzero factors are 1 except as listed below (a listed 1 is harmless). Let h=|E|−2n+2 and let g=1 for n even, 2 for n odd.

| Regime | Factors of B apart from units | Factors of C apart from units |
|---|---|---|
| m≥3 | (b−1)/g | (n−b)/g |
| m=2, b=2 | none | 2 |
| m=2, b odd | 2 repeated h−1, then 2(b−1) | 2 repeated h−1, then 2b |
| m=2, b even and b≥4 | 2 repeated h−1, then 2(b−1) | 2 repeated h, then b |

For the chart interpretation use the unordered balanced partitions into **b colors** of size m as a common index set. Let one chart read whether an edge is monochromatic and the other whether all P-blocks are rainbow. Their cross product is exactly `((b!)^(m−1)/b) C`. Before quotienting color labels, each of m blocks has an independent b! assignments. The probability of equal colors for vertices in different blocks is 1/b; in the same block it is zero. Dividing by b! to forget global color names proves the formula. At b=2 this gives Hardy's cross product; m=2 is a different cross product based on a perfect matching of colors.

## 2. Difference lattice: a third block is an integral buffer

Let A be the unsigned vertex/edge degree map and K=ker A. Use Hardy's four-cycle generators of K: the integral alternating vectors on four distinct vertices. This generation result includes n even in his application; the same all-field proof works at every n≥4. An annihilating edge cochain satisfies x_ij+x_0k=x_ik+x_0j for distinct 0,i,j,k, hence x_ij−x_0i−x_0j is constant on pairs off 0. Its dimension is n over every field. The four-cycle span has rank |E|−n at every prime and is saturated, so equals K.

Let W be the integer span of the differences of B columns. Interchanging u and v between the blocks {u}∪U and {v}∪V gives the vector
```
sum_{i∈U}(e_vi−e_ui) − sum_{i∈V}(e_vi−e_ui).
```
For m≥3, replace one a∈U by c not in either block, keep V unchanged, then subtract the resulting swap vectors. This gives any prescribed four-cycle, since the two blocks and the extra seat fit in 2b+1 vertices. Thus W=K. For m=2 perform the same comparison with c∈V, swapping a and c so both blocks remain complete. The result is twice the four-cycle. Therefore 2K⊆W⊆K.

For m=2 a partition with side indicator x has column modulo 2 equal to `1+δx`, where `(δx)_ij=x_i+x_j`. Its differences modulo 2 are exactly the cuts with an even-size side: differences of balanced indicators have even size and exchanging two vertices yields every generator of the even subspace on the vertices. Their span has dimension n−2 because constants form a one-dimensional kernel. Since K is saturated, K/2K embeds in the ambient binary edges. We obtain the exact description
```
W = { y ∈ K : y mod 2 is an even cut },
K/W ≅ (Z/2)^h .
```
A nonzero parity pattern in W has at least 2(n−2) odd coordinates, with equality on a cut of a two-element side.

## 3. A shortest parity test

For m=2, when y∈K, choose root 0 and let τ_ij=y_0i+y_0j+y_ij mod 2 on pairs off 0. The graph τ has even degrees and an even total edge count: its ith degree sums to zero by the degree equations for y at i and 0, and its total equals the sum of non-root edge readings modulo 2 since n−2 is even. The latter is zero by the degree equations and the zero root sum. Conversely τ=0 means y is a cut modulo 2, and the zero degree equations force that cut to be even.

On the non-root vertices choose a star centered at 1. It suffices to test the root triangles on every non-star edge **except one**: if all those tests vanish the only possible nonzero even-degree graph consists of the remaining non-star edge and its star path, a triangle, which has odd size. There are exactly h tests, and fewer binary linear readings cannot distinguish the 2^h elements of K/W. This is an explicit basis of checks, not merely an invariant-factor count.

## 4. The global degree and the possible attachment to binary torsion

The saturated regular-edge lattice L={y:Ay=t·1} has degree image gZ. Use a perfect matching for even n, a cycle for odd n, and the handshake parity constraint for odd n. For m≥3, difference lattices already equal K, so adjoining a column gives one factor equal to its degree divided by g.

For m=2, choose degree-one lift M, for example a perfect matching. In L/W a column of degree d imposes the relation (v,d) in (Z/2)^h⊕Z, with v its zero-degree class after subtracting dM. If d is odd the quotient splits as (Z/2)^h⊕Z/d, since a shift by 2-torsion isolates the odd relation. If d is even, v=0 gives that same direct product, while v≠0 combines one binary factor and the degree into a single factor 2d. For B an even d=b−1 has mod-2 representative 1+δx, not a cut by any triangle sum. For C an even d=b has representative δx, already an even cut. This proves the table, with h=0 at b=2. Consequently the rank and elementary divisors include the global degree, not just the zero-degree sublattice.

## 5. A prime-debit interpretation with a precise limit

Choose pairwise distinct odd row primes r_e. For each two-block partition take an incoming prime q_P with v₂(q_P−1)=1 and with v_{r_e}(q_P−1) prescribed by B_P, equal to 0 or 1. These simultaneous prescriptions are possible: use residue 3 mod 4, residues 2 or 1+r_e mod r_e², and Dirichlet's theorem on the resulting reduced progression. Choose the primes distinct and outside the tracked rows. Extra prime factors of q_P−1 are not controlled.

For a [Carmichael signed exchange](cauchy_carmichael_connected_shave_arity_20261211.md) using only this candidate bank, compare tracked predecessor-debit changes after self-powers/untracked rows have been moved to the other side of the row equations. If the required change has all vertex sums zero, its total coefficient sum is zero because every candidate has the same nonzero vertex degree. Its tracked debit must therefore lie in W. In particular a required alternating four-cycle cannot be supplied when n≥6: it has just four odd coordinates. It passes all degree tests and every odd-prime test on the signed lattice, so the binary obstruction is genuine. With three or more blocks that specific signed obstruction vanishes. These conclusions are only for the projected, restricted bank: an integral signed solution may fail 0/1 selection or extra rows, and an external candidate can defeat a restricted exclusion. This is not a restriction proved on all inverse-totient supports.

## Exact replay

The following enumerates B and C and verifies their full nonzero Smith forms by integer operations, including the odd-degree normalization at (n,b)=(9,3).

```js
function* choose(A,b,i=0,s=[]){if(!b){yield s;return;}for(let j=i;j<=A.length-b;j++)yield* choose(A,b-1,j+1,[...s,A[j]]);}
function* parts(A,b){
 if(!A.length){yield [];return;}
 for(const rest of choose(A.slice(1),b-1)){
  const C=[A[0],...rest], B=A.filter(x=>!C.includes(x));
  for(const partition of parts(B,b))yield [C,...partition];
 }
}
function snf(M){
 const a=M.map(r=>r.map(BigInt)),n=a.length,m=a[0].length,ds=[];
 for(let k=0;k<Math.min(n,m);k++){
  let r=-1,c=-1;
  for(let i=k;i<n&&r<0;i++)for(let j=k;j<m;j++)if(a[i][j]){r=i;c=j;break;}
  if(r<0)break;
  [a[k],a[r]]=[a[r],a[k]];
  const colswap=(i,j)=>{for(const row of a)[row[i],row[j]]=[row[j],row[i]];};
  colswap(k,c);
  while(true){
   let restart=false;
   for(let i=k+1;i<n;i++)if(a[i][k]){
    const q=a[i][k]/a[k][k];for(let j=k;j<m;j++)a[i][j]-=q*a[k][j];
    if(a[i][k]){[a[k],a[i]]=[a[i],a[k]];restart=true;break;}
   }
   if(restart)continue;
   for(let j=k+1;j<m;j++)if(a[k][j]){
    const q=a[k][j]/a[k][k];for(let i=k;i<n;i++)a[i][j]-=q*a[i][k];
    if(a[k][j]){colswap(k,j);restart=true;break;}
   }
   if(restart)continue;
   let hit=-1;
   for(let i=k+1;i<n&&hit<0;i++)for(let j=k+1;j<m;j++)if(a[i][j]%a[k][k]){hit=i;break;}
   if(hit<0)break;
   for(let j=k;j<m;j++)a[k][j]+=a[hit][j];
  }
  ds.push(Number(a[k][k]<0n?-a[k][k]:a[k][k]));
 }
 return ds;
}
for(const [n,b] of [[4,2],[6,2],[6,3],[8,2],[8,4],[9,3],[10,5],[12,4]]){
 const V=Array.from({length:n},(_,i)=>i),P=[...parts(V,b)],E=[...choose(V,2)];
 const B=E.map(([u,v])=>P.map(p=>+(p.some(c=>c.includes(u)&&c.includes(v)))));
 const R=E.length-n+1,h=E.length-2*n+2;
 const runs=[];
 for(const [c,M] of [[0,B],[1,B.map(row=>row.map(x=>1-x))]]){
  const ds=snf(M),d=(c?n-b:b-1)/(n%2?2:1);
  let t;
  if(n>2*b || b===2) t=[d];
  else if(c&&b%2===0)t=[...Array(h).fill(2),d];
  else t=[...Array(h-1).fill(2),2*d];
  const expected=[...Array(R-t.length).fill(1),...t];
  if(ds.join()!==expected.join())throw Error(JSON.stringify({n,b,c,ds,expected}));
  runs.push(ds.reduce((f,x)=>(f[x]=(f[x]??0)+1,f),{}));
 }
 report({n,b,cols:P.length,runs});
}
```

## Transfers

- [March cycle Walsh signs](https://github.com/eliottcassidy2000/math/commit/0485efbe4321eebc7c6079d3cf75577189fa9b57): move from whole-column cancellation to a minimal family of binary triangle reads; the Walsh coefficient formulas themselves do not transfer.
- [July line-metagraph score complements](https://github.com/eliottcassidy2000/math/commit/e6fae265fc82d824ef45a3b5d4c9433e5b1d0d13): isolate a fixed degree from the difference lattice, then check whether complementation changes the boundary attachment.
- [October shared-frame arithmetic](https://github.com/eliottcassidy2000/math/commit/f7abf1477eafefcecf43566c2b4b2cf325978b54): keep the same labels for the local checks and the global gluing. It is the identity δx on a common frame, not the two separate weight distributions, that computes the lattice.
- Parmenides's Golay repair partitions, Heraclitus's matching pentad, Hadamard's short-error line collisions, and Kaczynski's depth asymmetry suggested computing the minimal read family and testing whether independent 2-primary factors really remain separate. No Golay extension is claimed.

Next: look for an actual forced Carmichael candidate pool whose attainable debit differences have a comparably small syndrome test and prove that outside candidates within the grade cap preserve it.
