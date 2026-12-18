# Several relocated probes: recover the whole affected Smith tail by deleting on the residue tree

This extends the [single-relocation law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/83d3780d92482d6c2596e7d9e570e8963c905a36/sources/witt-thick-circle-one-relocated-probe-and-first-defect.md). Begin with a full depth-r transversal A in a DVR with residue size q, N=q^r. Replace t of its offsets by t distinct new offsets (distinct also from remaining old ones), obtaining U. Write w(j)=Σ_(h≥1) floor(j/q^h). The affected Smith exponents can be computed without scanning the unchanged transversal branches. Unlike the one-relocation case, the first N−t exponents need not stay unchanged.

## Deletion formula

For any distinct offset set T put E(T)=Σ_(x<y in T) v(x−y) and I_T(x)=Σ_(y≠x in T) v(x−y); the ordering in the first sum is immaterial. If S_m(U) is the sum of the m smallest Smith exponents of its square Newton evaluation bank, then
```
S_m(U) = min_{|T|=m, T⊂U} E(T).
S_(N−k)(U) = E(U) − max_{|J|=k} [Σ_(x∈J) I_U(x) − E(J)].
```
Indeed S_m is the least valuation of any m-row, m-column minor. For fixed rows, every alternant is divisible integrally by the Vandermonde on those rows and the initial m monomial columns attain it. Newton and monomial columns are related by an integral triangular change of basis. The second identity just removes the incident pairs, with internal pairs counted once. The unmodified set is contained in U, so its prefix agreement gives a lower bound on the prefix agreement of U by the universal lower bound and inclusion monotonicity of the residue merge.

That bound is computed from the *unmodified subset* by the first-defect recursion and can be shorter than N−t. For example, deleting the two even offsets in a complete depth-two binary packet leaves two odd offsets, whose first two exponents are 0,1 rather than 0,0. 

## Sharp placement-free bound from the undeleted transversal

Let F_r(m) be the fewest omissions from a complete depth-r packet required to make its first-defect index strictly less than m, counting packet exhaustion as a defect. Use F_r(0)=∞, F_r(m)=0 for m>q^r, and F_0(1)=1. For 1≤m≤q^r write m=qa+b, 0≤b<q. Then
```
F_r(qa)   = F_(r−1)(a),
F_r(qa+b) = min(F_(r−1)(a), (q−b+1) F_(r−1)(a+1))   if b>0.
```
By the first-defect merge formula, a child with index <a suffices and is necessary for b=0. Otherwise all children must survive at least a reads, and to fall below qa+b at least q−b+1 children must stop at a. These omissions add independently. In using F_(r−1)(a+1) for the latter option, if any minimizing child instead stops below a then the first option already costs no more; thus taking the displayed minimum is exact. The bound for the final packet containing the unmodified subset follows whenever t<F_r(m). Sharpness here is for the unmodified subset; the new probes may restore some missing reads.

## Exact compression and the last two exponents

For k≤K, compute the formulas by a residue trie split. At a node of depth h, distribute k deletions between its children and add their optimal retained pair energies from depths >h. Each child's own contribution is binom(n_child−k_child,2), for sharing that next residue digit, where n_child is its count before deletions. Minimize by successive convolution of the child tables for k=0,…,K. At a branch of depth h≤r containing **no** edited paths, it is a complete transversal of size q^(r−h) after rescaling. Its optimal internal table for retaining m sites is Σ_(j<m) w(j), since balanced initial q-adic digit representatives realize this lower bound. Thus that entire branch can be replaced by one known table. At a singleton internal energy is zero; beyond depth r, only edited paths and the at-most-one previously unmodified offset in each affected class matter. If a branch of occupied offsets shares an arbitrarily long digit prefix, this shared length times binom(retained count,2) can be booked at once. No enumeration of unaffected offsets is required.

For clarity, with V=w(N−1), P=E(U)−E(A), and M=max_x(I_U(x)−V), the last exponent is V+M, and the total premium in the first N−1 exponents is P−M. In the two-relocation case, **if** the N−2 prefix agrees with the baseline, the two individual increments are P−M and M. The trie calculation verifies this condition or computes the earlier changes too.

Here are two dyadic banks where the prefix does agree and the same total premium splits differently. Start from {0,…,7} and remove 0,1. Adding 10,11 gives exponents (0,0,1,1,3,3,6,6); adding 10,12 gives (0,0,1,1,3,3,5,7). Both add four to the determinant valuation. The optical difference is whether the largest incident excess is two or three, not the total number of extra shared digits. For comparison, from {0,1,2,3} remove 0,2 and add 5,7: the result (0,1,3,4) has already changed at the second read. The two-hole prefix shortcut is therefore false in general.

The formula concerns the freely available normal probes and does not show that original Witt data supply any of these packets or their cross-prime lifts.

## Exhaustive check of the omission budget

This independently obtains each minimum from the child-index recursion on every retained subset and compares against the budget recursion: 66,080 subsets in all.

```js
function D(U,q){if(U.length<2)return U.length;
  const C=Array.from({length:q},()=>[]);
  for(const u of U)C[u%q].push(Math.floor(u/q));
  const z=C.map(c=>D(c,q)),m=Math.min(...z);
  return q*m+z.filter(x=>x>m).length;
}
function F(r,m,q){
  if(!m)return Infinity;if(m>q**r)return 0;if(!r)return 1;
  const a=Math.floor(m/q),b=m%q,v=F(r-1,a,q);
  return b?Math.min(v,(q-b+1)*F(r-1,a+1,q)):v;
}
let cases=0;
for(const [q,r] of [[2,4],[3,2],[5,1]]){
  const N=q**r,z=Array(N+1).fill(Infinity);
  for(let mask=0;mask<2**N;mask++){
    const U=[];for(let j=0;j<N;j++)if(mask>>j&1)U.push(j);
    const d=D(U,q);if(d<N)z[d+1]=Math.min(z[d+1],N-U.length);cases++;
  }
  for(let i=1;i<=N;i++){
    z[i]=Math.min(z[i],z[i-1]);if(z[i]!==F(r,i,q))throw Error([q,r,i]);
  }
}
if(cases!==66080)throw Error(cases);
```
