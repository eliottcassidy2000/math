# Confined Collatz: physical middle-site counts and finite exit-time moments

2026-12-25. The map is T(x)=x/2 for even x and (3x+1)/2 for odd x. This is a theorem about nonrepeating confined segments and their exit/repeat clock, not a total stopping-time or convergence theorem.

References: [sharp one-sided population entropy](https://github.com/eliottcassidy2000/each-problem/commit/6d9d712bf880a421ccfb14d2f846d0d0c82ebaf1), [finite inverse chart](https://github.com/eliottcassidy2000/each-problem/commit/fb788d5c63b09321d9f739d6639524c3ec13289b), [common-chart seven-predecessor and endpoint 42 bounds](https://github.com/eliottcassidy2000/each-problem/commit/7a5799c6b093a847d480ab8fb553e5878352c9cb), [independent split-count comparison](https://github.com/eliottcassidy2000/each-problem/commit/0ef26da341e835e2439284073d70b6ef24c577f1). Primary source for the finite affine parity vector: [Lagarias, The 3x+1 problem and its generalizations, section 2, (2.5)--(2.10)](https://web.williams.edu/Mathematics/sjmiller/public_html/372Fa15/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf#page=5). In particular the finite parity vector determines an affine map and is a bijection with residues modulo the dyadic length modulus. The two-time count below uses the same affine data in both directions.

## 1. Exact clipped CRT join

For I=[X,CX] intersected with the positive integers, let A_h be the starts with h confined edges and B_h be the distinct endpoints of such paths. The set M_{a,b}=B_a intersect A_b is precisely the set of physical middle sites of paths with a+b confined edges. All words here are literal, not independent random variables.

For a fixed past word w of length a and k odds write T_w(x)=(3^k x+R_w)/2^a. Its endpoint y must satisfy 2^a y=R_w mod 3^k. Conversely integrality of x forces its dyadic residue to be the unique word cylinder, so all intermediate steps are actual. All prefix height inequalities become affine inequalities in y; their intersection is one clipped interval J_w. For a fixed future word v of length b there is one residue y=r_v mod 2^b and one clipped interval J_v from its prefix height inequalities. Thus the pair (w,v) contributes exactly the intersection J_w intersect J_v intersect a single CRT residue modulo 3^k*2^b. Counting all pairs counts starts with a+b edges, not distinct middle sites, because a fixed middle can have multiple pasts. The seven-predecessor theorem below nine (42 at exact nine for logarithmic a) bounds that multiplicity. In particular F(a+b)/K <= |M_{a,b}| <= F(a+b). No independence is implied by coprime moduli.

## 2. A genuine exit-time moment theorem

Take 3<C<=9, rho=log_3 C-1 and E=E(rho) from the cited physical-population theorem. Sample x uniformly from I. Let D(x) be the number of edges up to the last distinct confined site (stop on exit or first repeat). Then for every q>0 satisfying

    (q+1)E < 1,

the q-th moment of D converges as X tends to infinity to the q-th moment of the following elementary exit clock: choose u uniformly in [1,C], then multiply u by independent fair factors 1/2 or 3/2 until outside [1,C]; count the completed edges before exit. Truncating on repeat is immaterial for each fixed finite time as X grows (a bounded-length cycle above X would require a nonzero log(3^k/2^a) to be canceled by O(a/X)).

Proof. Put h=floor(log_2 X). For t<=h, the same uniform phase-run word bound as the cited entropy theorem gives, for every epsilon>0,

    F(t) <= K_{C,epsilon} (t+1) X * 2^{-(1-E-epsilon)t}.

Indeed the actual correction is <=t/(3X ln 3), so enlarge the width by an arbitrarily small fixed amount and partition the phase interval at O(t) thresholds. The uniform irrational-rotation run estimate bounds words on each phase cell by 2^{(E+epsilon)t}; bounded t is absorbed in the constant. At C=9 use a fixed narrower flexible arc and charge the exceptional flexible coordinates outside it, including the third-sheet sites; the argument in section 2 of the cited population theorem is uniform in t<=h. Each word has at most O(X/2^t+1) starts by the dyadic-cylinder bijection; for t<=h this is O(X/2^t).

The same theorem yields F(h)=X^{E+o(1)}. Every nonrepeating path of length H>=h has H-h+1 DISTINCT h-window starts, so D<=h+F(h). Beyond h, therefore, the entire contribution to the normalized q-th moment is <=F(h)(h+F(h))^q/|I| = X^{(q+1)E-1+o(1)}. This tends to zero under the stated condition. Below h the displayed exponential bound gives a uniformly summable time tail. At every fixed t the parity classes have equal asymptotic density in each real subinterval after scaling by X; the actual affine correction is O_t(1/X) in log height. The finitely many boundary equality points have zero real measure. Thus the joint scaled initial coordinate and finite parity word converge to independent uniform u and fair bits. Nonnegative tail summation plus the proved uniform integrability establishes the moment claim.

At C=3 use the sharp factor-three logarithmic result [here](https://github.com/eliottcassidy2000/each-problem/commit/23db883b70971afc16f62a8b6b649db4cad4bbcd), or E=0 with an arbitrarily small width enlargement. This gives every fixed positive moment. At C=4 the isolated-flexible regime has E=log_3 4-1, and the certified moment range is q<(1-E)/E = 2 log(3/2)/log(4/3) = 2.81884... . The identical numerical scale occurs in the archived [physical first-drop phase deficit](https://github.com/eliottcassidy2000/math/commit/d060b99c57cca83a3e398ee9811942701fca2471), since that scale is log(3/2)/(log 2-0.5 log 3). This is an exact algebraic identity of thresholds, not equivalence of the two stopping laws.

### Two-sided refinement

Suppose a future theorem gives |M_{h,h}| <= X^{G+o(1)}, G>=0. Then the range in the moment theorem improves to (q+1)G<1. The part from h to 2h costs O(F(h)h^q/X)=o(1). The number with at least 2h steps is <=K|M_{h,h}| and every nonrepeating path has length <=2h+|M_{h,h}| (count its distinct middle sites). This gives the improved tail. In particular a subpower middle-site bound would certify all fixed moments. Both this hypothesis and a uniform logarithmic duration at C>3 remain open. A sparse-site bound alone cannot bound an orbit's time once it leaves I.

Likewise for s>0, the dyadically weighted sum of D(x)^q/x^(1+s), with each x in [2^j,2^(j+1)) assigned its band [2^j,C*2^j], converges if s>(q+1)E-1, or with G in place of E under the middle-site hypothesis. This is a confined version of the time/seed survival law, not a bound on the unconfined suffix.

## 3. Finite exact census

For each X=2^k and C listed, h=k. A and B are the two marginal cardinalities, M their literal intersection, H the maximum number of confined edges. All tested corridors are acyclic. Two independent implementations agreed on A,B,M at the jointly tested horizons through 2^19 (when a symmetric bank emptied before h, zero M is already certified; H lies within the corresponding two-edge bracket). The faster graph queue also computes H exactly through 2^21. In particular at C=4 the symmetric intersection is empty throughout. At C=9, 102902 and 63006 margins leave just 400 common middle sites at X=2^21, maximum actual length 64. No exponent or all-height claim follows from the table.

| X | C | A | B | M | H |
|---:|---:|---:|---:|---:|---:|
| 1024 | 4 | 17 | 15 | 0 | 15 |
| 1024 | 6 | 180 | 154 | 1 | 20 |
| 1024 | 8 | 512 | 343 | 21 | 29 |
| 1024 | 9 | 733 | 446 | 41 | 29 |
| 2048 | 4 | 19 | 18 | 0 | 17 |
| 2048 | 6 | 263 | 220 | 3 | 24 |
| 2048 | 8 | 749 | 514 | 30 | 29 |
| 2048 | 9 | 1132 | 699 | 61 | 32 |
| 4096 | 4 | 18 | 18 | 0 | 15 |
| 4096 | 6 | 374 | 318 | 4 | 27 |
| 4096 | 8 | 1170 | 800 | 26 | 32 |
| 4096 | 9 | 1792 | 1102 | 73 | 40 |
| 8192 | 4 | 29 | 27 | 0 | 20 |
| 8192 | 6 | 558 | 464 | 0 | 25 |
| 8192 | 8 | 1836 | 1241 | 29 | 32 |
| 8192 | 9 | 2805 | 1730 | 55 | 37 |
| 16384 | 4 | 36 | 32 | 0 | 21 |
| 16384 | 6 | 807 | 682 | 6 | 33 |
| 16384 | 8 | 2742 | 1853 | 44 | 39 |
| 16384 | 9 | 4385 | 2687 | 99 | 44 |
| 32768 | 4 | 48 | 42 | 0 | 23 |
| 32768 | 6 | 1131 | 961 | 16 | 35 |
| 32768 | 8 | 4228 | 2888 | 84 | 50 |
| 32768 | 9 | 6957 | 4252 | 167 | 50 |
| 65536 | 4 | 51 | 46 | 0 | 22 |
| 65536 | 6 | 1689 | 1409 | 1 | 32 |
| 65536 | 8 | 6571 | 4448 | 41 | 41 |
| 65536 | 9 | 10755 | 6673 | 135 | 50 |
| 131072 | 4 | 55 | 50 | 0 | 22 |
| 131072 | 6 | 2295 | 1957 | 8 | 39 |
| 131072 | 8 | 9876 | 6764 | 97 | 48 |
| 131072 | 9 | 16840 | 10413 | 173 | 52 |
| 262144 | 4 | 65 | 61 | 0 | 24 |
| 262144 | 6 | 3415 | 2877 | 7 | 39 |
| 262144 | 8 | 15381 | 10443 | 103 | 46 |
| 262144 | 9 | 26716 | 16407 | 201 | 46 |
| 524288 | 4 | 90 | 82 | 0 | 25 |
| 524288 | 6 | 5032 | 4185 | 8 | 42 |
| 524288 | 8 | 23574 | 16045 | 85 | 51 |
| 524288 | 9 | 41300 | 25541 | 254 | 56 |
| 1048576 | 4 | 110 | 100 | 0 | 27 |
| 1048576 | 6 | 6756 | 5794 | 12 | 46 |
| 1048576 | 8 | 35992 | 24521 | 129 | 67 |
| 1048576 | 9 | 64908 | 39948 | 308 | 67 |
| 2097152 | 4 | 144 | 131 | 0 | 33 |
| 2097152 | 6 | 10087 | 8451 | 0 | 41 |
| 2097152 | 8 | 56461 | 37990 | 148 | 61 |
| 2097152 | 9 | 102902 | 63006 | 400 | 64 |

Replay in O((C-1)X) operations and memory. On any corridor with a cycle, this code explicitly stops rather than silently treating the repeat as an exit.

```js
function census(X,C) {
 const N=(C-1)*X+1,h=Math.log2(X);
 const d=new Uint8Array(N),p=new Uint32Array(N),f=new Uint32Array(N),Q=new Int32Array(N);
 function next(i){let x=X+i;return (x%2?(3*x+1)/2:x/2)-X}
 for(let i=0;i<N;i++){let j=next(i);if(j>=0&&j<N)d[j]++}
 let n=0;for(let i=0;i<N;i++)if(!d[i])Q[n++]=i;
 for(let t=0;t<n;t++){
   let i=Q[t],j=next(i);if(j>=0&&j<N){p[j]=Math.max(p[j],p[i]+1);if(--d[j]===0)Q[n++]=j}
 }
 if(n!==N)throw Error("confined cycle");
 let A=0,B=0,M=0,H=0;
 for(let t=n-1;t>=0;t--){let i=Q[t],j=next(i);if(j>=0&&j<N)f[i]=f[j]+1;
   A+=f[i]>=h;B+=p[i]>=h;M+=(f[i]>=h&&p[i]>=h);H=Math.max(H,f[i]);}
 return [X,C,A,B,M,H];
}
for(let k=10;k<=21;k++)for(const C of [4,6,8,9])console.log(census(2**k,C));
```

Additional archive lenses: [March S71c Vandermonde 2/3 register](https://github.com/eliottcassidy2000/math/commit/25155afa4b2099c7e80367009c7b0e8de3f83a95), [October S42 stopped basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1), [unit-cut actual suffix time criterion](https://github.com/eliottcassidy2000/math/commit/2f69e7a43543cb1d32306e9fda92b4da627951a8). The new transfer prices time tails by a physical joint-address population; the old suffix condition still needs long excursions between bands.