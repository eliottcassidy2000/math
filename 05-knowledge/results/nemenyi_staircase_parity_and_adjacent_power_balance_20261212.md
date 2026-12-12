# Staircase growth, parity, and the consecutive-power obstruction

There are three different operations here: relocating a staircase boundary, preserving a parity charge, and preserving a power sum. The first two have exact marked dictionaries; they do not force the third.

## The two legs versus two hypotenuse layers

Write the staircase as δ_s={(x,y)∈Z_≥0² : x+y≤s−1}, with depth z=s−1−x−y and transverse label d=x−y. From δ_(s−2), one growth description retains the translated interior (shift both coordinates by 1), so the new cells are the union L of the two legs x=0 or y=0. The other retains the original corner copy, so the new cells are the two outer layers H with z=0 or 1. Both contain 2s−1 cells, but the equality is stronger than area: on each line x−y=d, L gives its first point and H its last point. Slide by (t,t), t=floor((s−1−|d|)/2). This is an exact bijection, preserves d, and commutes with x↔y. It does not preserve the depth: the total new depth is (s−1)² on L and s−1 on H, a difference (s−1)(s−2).

For a marked spine with vertices 1,…,N and chord (a,b) with b−a≥2, our coordinates are x=a−1 and y=N−b, with s=N−2. Thus d=a+b−N−1 and z=b−a−2. Reflection of the spine swaps x and y, so a fixed chord satisfies a+b=N+1. Its skip b−a−1 has parity N. Conversely every possible skip of that parity occurs once on the fixed seam. Along N→N+2 the skip parity is preserved; alternating all sizes gives no single stable fixed-seam parity. This is a literal marked version of the [April perpendicular line families](https://github.com/eliottcassidy2000/math/blob/536eea2ac430b1e9766359d1f20490a98d98c0e6/07-reflections/perpendicular-line-families.md). It does not require an unmarked tournament quotient to remember the spine.

## Adjacent blocks of lengths k+1 and k

**Credit and scope.** [Felten and Müller-Stach, Theorem 1](https://ems.press/journals/em/articles/13269), prove nonexistence for every integer exponent above two, without an upper cutoff. They also use the unmatched center and odd moments. The explicit real band, finite modular replay, and minimax examples without the adjacent-block restriction below are separate quantitative checks, not a claim that the remaining adjacent cases are open.

Put the unmatched term at c, and pair c−j with c+j for 1≤j≤k. Let K=k(k+1). The equation is
```
(c−k)^p+…+c^p = (c+1)^p+…+(c+k)^p,   c>k.
```
The mirror pairs cancel the even binomial moments. If S_j=∑_(a=1)^k a^j, the divided equation is
```
c = pK + sum_(r≥1, 2r+1≤p) 2 binom(p,2r+1) S_(2r+1) / c^(2r).
```
At p=1,2 there is no higher term. Hence the two initial starts are k² and 2k²+k, respectively, for every k. For instance c=12 at k=2 gives 10²+11²+12²=13²+14². The first higher moment is S_3=K²/4: exactly the square of a triangular number, and it makes c=pK fail for every p≥3. This is a signed version of the [July power-sum figure that first departs at cubes](https://github.com/eliottcassidy2000/math/blob/e908f9b65d49d5b510e41a914f7c7efd6bd9a5ce/07-reflections/the-third-figurate-triangle-power-sums-moser-and-the-two-plus-ones-deathstar-S59s.md), not an identification with that archived array. [Patel–Siksek's Bernoulli expansion](https://link.springer.com/article/10.1007/s40993-016-0068-0) is a related way of organizing coefficients, but treats a different Diophantine equation.

### A uniform nonintegrality band

For p≥3 define L=(p−1)(p−2)/(12p). There is exactly one real solution c=pK+δ in c>k; it satisfies
```
L − 2L²/(pK) < δ < L.
```
The right side of the divided equation is decreasing in c and exceeds pK, giving existence and uniqueness. The first correction evaluated at pK is precisely L. For the upper bound, put c_*=pK+L, t=pk/c_*≤1/(k+1) and x=L/(pK). For p=3,4 there are no terms beyond the first correction. For p≥5, S_(2r+1)≤k^(2r−2)S_3, and binomial ratios show the sum beyond the first correction, divided by the first correction, is at most ∑_(r≥2)6 t^(2r−2)/(2r+1)! < t²/16. The first term in that bound is t²/20 and subsequent ratios are at most t²/42. Now 2L/p≥2/25>1/16 for p≥5, so t²/16<2x. Hence the correction at c_* is less than L(1+2x)/(1+x)²≤L, giving δ<L. Evaluating just the first term at the true root then gives δ≥L/(1+δ/(pK))² > L−2L²/(pK).

For fixed p, substituting S_5=K²(2K−1)/12 into the divided equation refines this to
```
δ = L − [2L²/p − binom(p,5)/(3p^4)]/K + O_p(K^(-2)).
```
The bracket is positive and asymptotic to p/90 as p grows. This expansion takes k→∞ with p fixed; the strict two-sided band itself is uniform.

Since L=(p−3)/12+1/(6p), the fractional part of L is at least 1/(6p). The width of the band is less than p/(72K). Therefore **no integer solution for any p≥3 once K≥p²/12**. At smaller widths the exact candidates are finitely many per exponent. Modulo two, c and hence δ must be even. For odd p≥3 the odd pairs further force ceil(k/2) even modulo four (equivalently k≡0 or 3 mod 4). In particular p=3 through 26 are excluded by L<2 without a search.

The replay eliminates every exponent 3≤p≤4096: it examines 2418066 remaining exponent–width pairs, has 82760 integer candidates after the band and parity tests, and rejects every candidate by the displayed modular filters. For each modulus m the contribution of a full period of j is zero, since c−j and c+j each traverse all residues; only k mod m matters. This is a complete classification in the stated exponent range, it independently verifies that range of the already complete theorem.

### The unrestricted-count pattern is a different problem

Once the bases need not form two consecutive adjacent blocks, here are disjoint positive integer lists with p terms versus p−1 terms. The final column is the **least possible largest base** under distinctness of all bases across both sides, certified by exhaustive meet-in-the-middle at the displayed width and one below. This is a finite result for the displayed degrees; it does not require the left bases to be below all the right bases.

```
p   left bases                 right bases              common sum       min max
2   3,4                           5                                     25       5
3   1,5,9                         7,8                                  855       9
4   2,3,5,12                      4,9,11                             21458      12
5   1,5,10,13,14                  8,9,11,15                        1012243      15
6   2,6,7,9,16,17                 1,10,11,13,18                   41610595      18
7   6,10,12,15,17,18,20           2,5,7,9,11,22                 2519529824      22
8   2,5,9,11,15,16,22,24          1,6,7,14,17,18,25           172066842116      25
```
Scaling gives infinitely many at each listed exponent, not a construction for infinitely many different exponents. The search enumerates every (p−1)-subset at a given maximum and stores all its masks by exact sum. It then enumerates every p-subset and looks for a disjoint mask at its sum. Monotonicity in the maximum gives the lower bound for all smaller maxima. The replay below computes these widths from the larger witness bounds used in the initial search.

## What really splits into odd and even

- On a cycle, the unsigned two-neighbor rule is x_i+x_(i+1). Its integer Smith form has all unit factors except a final 2 for odd cycles or a final 0 for even cycles. More generally the unsigned incidence columns e_u+e_v of a connected graph span a primitive rank-(v−1) lattice if bipartite, and the index-two even-sum lattice otherwise: normalize the signs on a spanning tree, then a same-side edge contributes 2 in its one-dimensional quotient. Thus K₅ gives full rank five with a final factor 2, while K₃,₃ gives primitive rank five in six vertices. They are distinct nonplanarity obstructions, not planar duals. Neither is a planar unit-distance graph: equidistance rules out K₅, and two distinct circles cannot share the three neighbors of K₂,₃. By contrast regular polygons realize every degree-two cycle in the unit-distance plane, with two colors for even size and three for odd. This is a local comparison, not a Hadwiger–Nelson bound.
- At diameter d, the odd cycle of size 2d+1 hits the degree-two Moore bound, while the even cycle of diameter d misses by one. The [December rooted Moore chart](https://github.com/eliottcassidy2000/math/blob/a00de8dcfb72022958c6e18411c301840740f122/05-knowledge/results/rooted_moore_simplex_berggren_zsigmondy_27_20261208.md) distinguishes that degree-two triangle at a vertex from a ternary tree of triple-generating moves. The three Berggren generators are all identities modulo 2, so they preserve the parity types of the legs rather than exchanging the odd-cycle and even-cycle sectors.
- In the tournament itself, the skew-sign matrix at even size has an odd Pfaffian: every perfect matching contributes ±1 and there are an odd number of them. It is invertible over Q and mod 2. At odd size it has rank exactly N−1 over Q, by an even principal deletion, and its Pfaffian kernel vector is all ones modulo 2. So the dichotomy survives arbitrarily large N even where the fixed-chord fraction tends to zero.
- The power replay uses an exact cyclic residue filter, not a transfer to Collatz. The latter has its own marked dyadic address: v₂(3x+1)≥r selects exactly x≡−3^(-1) mod 2^r. Forgetting the address leaves parity, which cannot identify the later branch. That is the shared distinction between a true retained boundary condition and a coarse parity analogy.

## Replay

```js
function check(P){
 const mods=[8,16,3,5,7,11,13,17,19,23,25,27,29,31,37,41,43,47,49,53,59,61,64,67,71,73,79,83,89,97,101,103];
 const mp=(x,e,m)=>{let y=1;for(;e;e>>=1){if(e&1)y=y*x%m;x=x*x%m;}return y;};
 let widths=0,filtered=0,tested=0,hits=[];
 for(let p=3;p<=P;p++){
  const ep=BigInt(p),a=BigInt((p-1)*(p-2)),b=12n*ep;
  if(a<=b)continue;
  const rows=mods.map(m=>[m,Array.from({length:m},(_,i)=>mp(i,p,m))]);
  for(let k=1;12*k*(k+1)<p*p;k++){
   widths++;
   if(p%2 && Math.ceil(k/2)%2)continue;
   const K=BigInt(k*(k+1)),c0=ep*K, den=b*b*c0, lower=a*b*c0-2n*a*a;
   let d=(a-1n)/b;d-=d%2n;
   for(;d>0n&&d*den>lower;d-=2n){
     const c=c0+d;filtered++;
     const ok=rows.every(([m,v])=>{const t=Number(c%BigInt(m));let z=v[t];for(let j=1;j<=k%m;j++)z+=v[(t-j+m)%m]-v[(t+j)%m];return z%m===0;});
     if(!ok)continue;tested++;
     let diff=c**ep;
     for(let j=1n;j<=BigInt(k);j++)diff+=(c-j)**ep-(c+j)**ep;
     if(diff===0n)hits.push([p,k,String(c)]);
   }
  }
 }
 return {P,widths,filtered,tested,hits};
}
const r=check(4096);
if(r.widths!==2418066||r.filtered!==82760||r.tested!==0||r.hits.length)throw Error(JSON.stringify(r));
```

Exact distinct-base minimax replay:

```js
function smallest(p,UB) {
 function scan(N){
  let hit=null;
  const pow=Array.from({length:N+1},(_,i)=>BigInt(i)**BigInt(p));
  const M=new Map();
  function rec(k,i,m,s,cb){
   if(hit)return;
   if(!k){cb(m,s);return;}
   for(let j=i;j<=N-k+1&&!hit;j++)rec(k-1,j+1,m+(1n<<BigInt(j-1)),s+pow[j],cb);
  }
  rec(p-1,1,0n,0n,(m,s)=>{const row=M.get(s);if(row)row.push(m);else M.set(s,[m]);});
  rec(p,1,0n,0n,(a,s)=>{const b=M.get(s)?.find(m=>!(a&m));if(b!==undefined)hit=[a,b,String(s)];});
  const decode=m=>Array.from({length:N},(_,i)=>i+1).filter(i=>m&(1n<<BigInt(i-1)));
  return hit&&[decode(hit[0]),decode(hit[1]),hit[2]];
 }
 let low=2*p-2,high=UB;
 if(!scan(high))throw Error("bad upper");
 while(high-low>1){const mid=(low+high)>>1;if(scan(mid))high=mid;else low=mid;}
 return [p,high,scan(high)];
}
const limits=[5,17,24,27,31,28,27];
const result=limits.map((u,i)=>smallest(i+2,u)[1]);
if(String(result)!=="5,9,12,15,18,22,25")throw Error(String(result));
```
