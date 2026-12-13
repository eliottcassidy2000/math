# Sevenfold Chan–Pak paths from the eight-state Alexander register

## 1. The optimal state action carries an extra factor of nine

Starting points: [the optimal eight-state register](https://github.com/eliottcassidy2000/math/commit/b7d86340f97f7462c21e2c2be9e7bdf8f086bb72), [the earlier p/7p paired transfer](../05-knowledge/results/chanpak_moore_tandem_shell_transfer_20261201/CHAN-PAK.md), and [Chan–Pak's original question](https://arxiv.org/abs/2308.10214). Here H is actual directed Hamiltonian paths, not paths modulo symmetry. Labels and states are different.

Use Paley(7), with differences D={1,2,4} in Z/7. A translation fixes no Hamiltonian path as an ordered object. For ordered nonempty r-path covers the same assertion holds. The exact signature by r=1,…,7 is
```
(189,1638,6678,15120,20160,15120,5040).
```
The profile was recorded in [Session 197 §5](../session197/orbit-wildcard/PROOF.md#5-a-universal-profile-switch-on-seven-orbit-modules), which reports content 21. The gcd of its displayed ordered signature is actually **63**. This means the sevenfold factor from the action understates the arithmetic restriction by a factor of nine. For comparison, the non-Paley circulant with differences {1,2,3} has the same signature except for the first entry (175), and the gcd becomes **7**. The six non-Paley winning difference sets on Z/7 are all related by multipliers. The table follows from the subset recurrence in the replay below.

If a translation of order seven fixes every vertex outside one Paley orbit, contacts across that orbit are homogeneous. More generally any tournament with a homogeneous Paley(7) module has H divisible by 63: collapse every maximal run through the module to a placeholder and sum the signature entries against the resulting nonnegative integer skeleton counts. Thus such a tournament cannot realize 7p for a prime p. This is a restriction on an exact symmetry, not an inference from a shared number.

The [Session 196](../session196/orbit-spectrum/PROOF.md) small sevenfold counts pair with the following standalone prime witnesses on 8/10 and 9/10 vertices: p=593 and 827. For the 7p witness use the marked cores with out-neighbor bitmasks [2,8,3,5] and [8,1,3,6], mark at index 0 in each. The cores have H=5, one port of degree one, and two-run coefficients 2 and 3 respectively. Replacing the mark by the {1,2,3} circulant gives 5·175+2·1638=7·593 and 5·175+3·1638=7·827. Standalone witnesses for the primes are [242,200,11,49,134,22,60,108] and [16,321,11,51,38,263,189,63,221]. This does not realize all primes. The 10-vertex order is minimal for a prime cofactor of 7 in a tournament with just one rotating 7-orbit and all other vertices fixed: at order at most 9 the collapsed core is transitive or a directed triangle. A transitive core has no split runs, so the cofactor is 25 or 27. A triangle gives 3·175+1638 or 3·189+1638, whose cofactors 309 and 315 are composite.

## 2. Two coupled Paley orbits escape the ninefold extra restriction

Take two Paley(7) blocks, with x in the first beating y in the second iff y−x belongs to a seam S⊆Z/7. Simultaneous translation remains an automorphism, but if S is nonempty and proper neither whole block is a module. The following complete finite census reports H/7, with frequencies in parentheses. Complementary sizes share the same table (reverse all arcs and apply x↦−x on both labels).

| Seam size or complementary size | H/7 (number of seams at each size) |
|---:|---|
| 0 | 5,103 (1) |
| 1 | 675,771 (7) |
| 2 | **2,163,467 (21)** |
| 3 | 3,493,371 (7); 3,512,847 (7); 3,522,239 (21) |

The only prime cofactor in this 128-seam family is 2,163,467 by trial division. Its total is 15,144,269. The prime cofactor was already exhibited in [Session 197 §6](../session197/orbit-wildcard/PROOF.md#6-two-synchronized-paley-orbits-give-a-module-indecomposable-7p-graph) for S={1,3}, equivalent to {0,1} by an allowable scale and shift. The present table locates that witness among all same-oriented Paley seams. The classes at each size can be explored under translations and multiplication by 2 of the seam, both realized by relabeling; weight two is a single orbit. No seam with a prime cofactor preserves the simultaneous affine C7⋊C3 on the blocks, even after independently shifting their origins: an order-three multiplier on differences has orbits of sizes 1,3,3, so weights 2 and 5 cannot be fixed. At least 14 vertices are necessary to escape the one-module restriction by another 7-orbit while keeping order-seven symmetry and a Paley orbit. This method proves the 7p endpoint for this large prime, not the p endpoint. The two smaller pairs above supply both endpoints.

## 2a. Backwards lift of two archived orbit primes

The [December 3 full census](../05-knowledge/results/paley21_quintic_ports_20261203/PALEY.md) already found the five possible prime cofactors with two rotating seven-orbits. An independent enumeration also separates them by the blocks and seam weight (both blocks may use any of their eight circulants; counts here are labeled difference-set encodings, with ordered blocks):

| Prime cofactor | Block types | Seam weights | Encodings at each weight |
|---:|---|---|---:|
| 2,158,693 | carousel/carousel | 2,5 | 84 |
| 2,163,467 | Paley/Paley | 2,5 | 42 |
| 3,513,421 | mixed | 3,4 | 84 |
| 3,520,009 | mixed | 3,4 | 84 |
| 3,550,843 | carousel/carousel | 3,4 | 42 |

**Both endpoints now have explicit witnesses for 2,163,467 and 3,513,421.** A binary word codes incidences of one apex with an ordered transitive spine, 1 meaning the apex beats the site. The two words are respectively `1100101111110001011010` and `11010010110001110111110` (tournaments on 23 and 24 vertices). The first 7p witness is in Section 2. For the second use difference sets {1,2,4} and {6,5,4} and seam {0,1,2}; its total is 24,593,947. Trial division certifies the prime cofactors.

There is a direct short certificate for a word. If the before-apex and after-apex spine pieces are both nonempty, let a be the largest index before the apex and b the smallest after it. Necessarily w[a]=0 and w[b]=1. For a>b there are exactly 2^(a−b−1) allocations (the sites strictly between b and a are free); for a<b there is one iff b=a+1. Empty pieces contribute one each when the first bit is 1 or the last bit is 0, respectively. This independently verifies both words without exponential subset DP. No word in this architecture realizes the three other prime cofactors, by exhaustive prefix recursion using the [one-apex accumulator](../05-knowledge/results/simplex_tournament_mod18_20261205/ELECTRICAL-FANO-70-CHAN-PAK.md#3-a-concrete-integer-lifting-result-31217-and-its-exact-dyadic-continuation). A strong witness in a different architecture is not excluded.

## 3. The exact connection to the golden quintic is the Sylow normalizer

For the [golden trace quintic](../05-knowledge/results/golden_quintic_recursive_colors_20261203/QUINTIC.md), D5(X)−3, the roots are zeta^j u+zeta^(−j)u^(−1), with u^5=phi^2. Its Galois group is the affine normalizer F20=C5⋊C4 in S5. There are six Sylow-5 subgroups in S5. Marking one is equivalent to choosing one of six unordered complementary pairs of undirected pentagons: a generator of the subgroup traces a pentagon, its square the complementary one. For any irreducible quintic, the Galois group fixes one of the six iff it lies in a conjugate of F20, which is the radical-solvability criterion ([Dummit's explicit sextic](https://site.uvm.edu/ddummit/files/2021/04/Solving_Solvable_Quintics__Math_Comp_57_no195_1991__pp_387_401.pdf)). A chosen subgroup supports four translation-invariant **directed** tournaments, obtained by choosing one winning difference from each opposite pair. The multiplier group acts freely on those four. Keeping one oriented board instead of the complementary pair reduces the stabilizer from F20 to C5 and would wrongly reject the golden quintic. Intersecting with A5 gives D10, so the six packets each split into two converse pairs under the A5 transport. In particular for the golden splitting field, a good Frobenius fixes a directed refinement iff its multiplier is 1 (rational prime ≡1 mod 5), whereas the golden unordered packet is fixed globally.

For the horned exterior the relevant finite images are perfect. The first possible nontrivial permutation image needs five labels (A5), and in the optimal Boolean chart GL(3,2), the Sylow-7 normalizer has order 21. Hence there are exactly eight Sylow-7 subgroups. A Sylow-7 subgroup has two converse Paley orientations preserved by its full normalizer, yielding two eight-state orbits. Indeed an odd stabilizer in GL(3,2) containing C7 has order 7 or 21; in either case its Sylow 7 is unique. The other six orientations are not preserved by the order-three multiplier. Each therefore has stabilizer C7 and belongs to a 24-state orbit; these orientations are distinct across Sylow subgroups because of the same uniqueness argument. Thus the solvable quintic has **six unordered packets with four directed refinements each**, while the optimal perfect read has **eight Sylow packets each with two Paley orientations**. The less symmetric seven-orbit count witnesses use the 24-state tier. Do not confuse that with the 7p count itself, or with a proof using only group indices.

## Replay

```js
function ends(A) {
  const n=A.length,Q=1<<n,E=new Float64Array(Q*n);
  for(let i=0;i<n;i++) E[(1<<i)*n+i]=1;
  for(let s=1;s<Q;s++) for(let t=s;t;t&=t-1) {
    const i=31-Math.clz32(t&-t),v=E[s*n+i];
    if(v) for(let w=A[i]&~s;w;w&=w-1) {
      const j=w&-w;
      E[(s|j)*n+31-Math.clz32(j)]+=v;
    }
  }
  return Array.from({length:Q},(_,s)=>E.slice(s*n,(s+1)*n).reduce((a,b)=>a+b,0));
}
const H=A=>ends(A).at(-1),R=[1,2,4],L=[1,2,3];
const circ=D=>Array.from({length:7},(_,i)=>D.reduce((a,d)=>a|(1<<((i+d)%7)),0));
function signature(A) {
  const h=ends(A),Q=1<<A.length,F=Array.from({length:Q},()=>Array(A.length+1).fill(0));
  F[0][0]=1;
  for(let s=1;s<Q;s++) {
    F[s][1]=h[s];
    for(let r=2;r<=A.length;r++) for(let t=(s-1)&s;t;t=(t-1)&s) F[s][r]+=h[t]*F[s^t][r-1];
  }
  return F.at(-1).slice(1);
}
function substitute(S,U) {
  const m=U.length,n=m+S.length-1,A=Array(n).fill(0);
  const pi=i=>i<m?0:i-m+1;
  for(let i=0;i<n;i++) for(let j=0;j<n;j++)
    if(i!==j&&((i<m&&j<m)?(U[i]>>j&1):(S[pi(i)]>>pi(j)&1))) A[i]|=1<<j;
  return A;
}
function two(mask) {
  const A=[...circ(R),...circ(R).map(x=>x<<7)];
  for(let i=0;i<7;i++)for(let j=0;j<7;j++)
    if(mask>>((j-i+7)%7)&1) A[i]|=1<<(j+7);else A[j+7]|=1<<i;
  return A;
}
function prime(p) {
  if(!Number.isInteger(p)||p<2)return false;
  for(let j=2;j*j<=p;j++)if(p%j===0)return false;
  return true;
}
console.log(signature(circ(R)),signature(circ(L)));
for(const [p,S,A] of [
  [593,[2,8,3,5],[242,200,11,49,134,22,60,108]],
  [827,[8,1,3,6],[16,321,11,51,38,263,189,63,221]]
])if(!prime(p)||H(A)!==p||H(substitute(S,circ(L)))!==7*p)throw Error("prime pair");
const bins=Array.from({length:8},()=>({}));
for(let mask=0;mask<128;mask++) {
  const k=mask.toString(2).replace(/0/g,'').length,p=H(two(mask))/7;
  if(!Number.isInteger(p))throw Error("symmetry");
  bins[k][p]=(bins[k][p]||0)+1;
}
console.log(bins, Object.keys(Object.assign({},...bins)).map(Number).filter(prime));
```
