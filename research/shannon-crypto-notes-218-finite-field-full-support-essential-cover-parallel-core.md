# Finite-field full-support essential cube covers: parallel core and a 3-to-5 transition

## Dedicated 000218 reading

[000218 essential cube covers](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000218-cube-essential-cover-size) proves the exact real bound ceil(n/2)+1 by a crowded-set growth argument based on the permanent splitting theorem of 000214. A small support block is frozen at a private-witness vertex, and a new crowded set on remaining variables enlarges the block until it is the whole essential cover. Its characteristic-zero proof explicitly does not extend to finite fields: p parallel residue hyperplanes cover any sufficiently long Boolean cube. We read intro, two and grow mathematical TeX; formal build not rerun. The following is a finite-field structural refinement for **full-support** coefficient rows, not a general finite-field essential-cover classification.

## Exact single-plane concentration at even support

Fix an odd prime p and a plane sum_{i=1}^n a_i x_i=b over F_p, with all a_i nonzero and x_i independent uniform bits. Fourier inversion followed by weighted Hölder gives

    Pr[sum a_i x_i=b] <= A_p(n) := (1/p) sum_{t in F_p} |cos(pi t/p)|^n.

Indeed the Fourier product has absolute values |cos(pi t a_i/p)|, and multiplication by a_i permutes the p frequency locations. Hölder with n equal exponents gives the displayed bound. For even n the bound is exact: take all a_i=1 and b=n/2; after centering, the Fourier terms are nonnegative cos^n. This formula retains the physical nonzero coefficient support rather than merely the number of rows.

Consequently if (p−1)A_p(n)<1, no p−1 full-support planes can cover the cube. The p parallel planes using every residue do, and they are essential for n>=p−1 by the consecutive sum range. In particular for n>=p−1 and

    n > 2 log(p−1)/(-log cos(pi/p))

the minimum full-support essential cover size is exactly p. This is a sufficient cutoff O(p² log p), not claimed sharp for general p. The direct frequency sum improves it, e.g. p=5,n=10 suffices (cos(pi/5)^10 and cos(2pi/5)^10 may be evaluated in Q(sqrt(5))). At p=3 all n>=3 have min size 3 by the same bound.

## A large common parallel core forces few exceptional columns

Suppose p planes, all with all n coefficients nonzero, cover the Boolean cube in F_p. Each column of their p-row coefficient matrix, up to nonzero scalar, has one of (p−1)^(p−1) normalized projective types. If

    n > (p−2)(p−1)^(p−1),

at least p−1 columns have one common projective type. Rescale rows so those core columns are identical across rows (their coefficients can vary within the core). Their subset sums fill F_p by repeated Cauchy–Davenport. Write z for the remaining binary coordinates and let b be the row constant vector after row scaling. Then the p planes cover the original cube iff for every z,

    b − A z is a permutation vector of F_p.

The reason is that the common core scalar covers every field value after fixing z, while there are exactly p row levels. Also b itself is a permutation, so label rows by it. This condition guarantees essentiality automatically, since every fixed z has a private core value per row.

For any pair of distinct rows r,s, the nonzero coefficients in their difference along the remaining columns number at most p−2. Otherwise their Boolean subset sums fill F_p again, giving equal levels somewhere. Thus every row pair has at most p−2 differences; the physical columns not proportional to the core are exactly the nonconstant columns of A. Furthermore sum_{rows} a_{rj}=0 for every column because b and b−column are permutations. A nonconstant column must then contain at least THREE distinct entries: if only c,d occur with nontrivial multiplicity h, its sum is h(c−d)≠0. At least 2p−3 row pairs disagree on a column with three or more values (minimum at multiplicities p−2,1,1). Double counting yields

    # noncore columns <= floor[ p(p−1)(p−2)/(2(2p−3)) ].

This is independent of n. Thus a minimal-size cover on a huge full-support board is constrained to a common parallel phase with a bounded named exception bank. It is the actual affine permutation condition, not just a common histogram.

## Sharp ternary and five-level cases

For p=3 every nonzero coefficient lies in {1,−1}. The three-distinct-value condition is impossible for a full-support nonconstant column. In fact every full-support 3-plane cover of {0,1}^n for n>=3 is parallel, even without the large-core hypothesis: if rows are not all proportional, choose two coordinates whose ratio differs between rows. On every square fiber varying those two coordinates there are two lines of one slope and one of the opposite slope. In the binary square over F_3, a line of such a slope meets either its unique diagonal (two corners), one corner, or none. A mixed-slope triple can cover the square only if the minority slope line is its diagonal. (If that line is a singleton, the two majority-slope lines cannot cover the other three corners: one diagonal plus one singleton covers three only when the missing singleton is on the other diagonal, and that missing singleton lies on the minority diagonal, not a singleton minority line.) Hence the minority line must have the fixed diagonal intercept in EVERY restriction. Varying a third coordinate changes this intercept because of full support, contradiction. At n=2 the same mixed-slope cover contains both diagonals and a redundant extra plane; hence an essential 3-plane cover is parallel there too. Direct exhaustive normalized plane-triple census at n=2,3,4,5 gives respectively 2,4,8,16 essential 3-plane covers, all parallel.

For p=5 and a common core of >=4 columns, there are exactly at most THREE nonparallel columns, sharper than the general bound of four. This is an exact small finite classification: normalize each remaining column by subtracting its row-0 entry, which does not change the permutation condition. A nonconstant column d then has d_0=0, b−d a permutation fixing 0, and d does not use every field value (otherwise no common shift could make its original entries nonzero). Conversely these are precisely the single-column candidates. Enumerate permutations of 1,2,3,4 to generate 20 such d. Enumerate nondecreasing multisets from these 20; recursively keep a new d iff every previous subset sum plus d has permutation complement b−sum. The exact counts for 0,1,2,3,4 columns are 1,20,40,10,0. Repetitions included; the general bound excludes larger. A 3-column witness is

    (0,3,3,1,3), (0,2,1,0,2), (0,2,0,0,3).

Add respectively 1,1,1 (or any avoiding translation per column) to make all entries nonzero: first becomes (1,4,4,2,4); second (1,3,2,1,3); third (1,3,1,1,4). Each of the 8 subset choices gives five distinct levels up to a common translation. Extend by arbitrarily many common all-one columns, obtaining genuine essential 5-plane covers with three exceptional named variables. The distinction p=3 vs p=5 is a structural transition, not a claim about Fermat primality.

Reproducible exact finite enumeration:
```js
const p=5, b=[0,1,2,3,4], D=[];
function perm(a,R) {
  if(!R.length) {
    const d=a.map((v,i)=>(i-v+p)%p), s=new Set(d).size;
    if(s>1&&s<p)D.push(d); return;
  }
  for(let i=0;i<R.length;i++)perm([...a,R[i]],R.filter((_,j)=>i!==j));
}
perm([0],b.slice(1));
const count=[0,0,0,0,0];
function dfs(start,k,S) {
  count[k]++; if(k===4)return;
  for(let i=start;i<D.length;i++) {
    const P=S.map(v=>v.map((x,j)=>(x+D[i][j])%p));
    if(P.every(v=>new Set(v.map((x,j)=>(j-x+p)%p)).size===p))
      dfs(i,k+1,[...S,...P]);
  }
}
dfs(0,0,[b.map(()=>0)]);
// D.length=20, count=[1,20,40,10,0]
```

## Three archive transfers

- [Controlled fourth moment vs odd count](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/controlled-fourth-moment-versus-odd-count-bank.md): the first moment of the permutation rows already detects a two-level nonconstant column; retaining actual pair differences supplies the stronger bound rather than just the sum.
- [Common-phase distinct endpoint words](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-phase-distinct-endpoints-word-count.md): common scalar core and named row levels are a literal shared phase with distinct labels. Here the p row levels form exactly a permutation for every exceptional-coordinate choice.
- [Cyclic wheel passive nonunits](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-wheel-passive-nonunits-reveal-lower-fibers.md): Fourier expansion of nonzero coefficients retains a physical frequency profile; the full-support condition is critical and cannot be replaced by arbitrary zeros. This is a finite-field cover theorem, not a prime-pattern result.

The peer's saturated-coordinate real cover uses orthogonal increments for an ordered real palette; the finite-field branch instead uses Cauchy–Davenport and modular moment parity, and the coefficient-support restriction matters. The ternary absence of exceptions and five-level exact three-exception census are another concrete modular 3-to-5 phenomenon.
