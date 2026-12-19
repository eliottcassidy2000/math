# The finite lower edge of the chord–disk Hamilton spectrum

The [chorded Young decoder](./fermat-chorded-young-staircase-gauss-hamilton-decoder-and-circular-collatz-wedge.md) has an exact finite-radius lower spectrum, finer than the [log-periodic limiting law](./chord-disk-lower-endpoint-exact-fourfold-scaling.md). Within every fixed multiple of the bottom gap scale, arbitrarily large disks reduce to a single finite central Young board. The same truncation gives a marked Collatz statement: all seeds in those classes are 1 modulo a large power of four, and every such positive seed above 1 first descends at step two. It cannot cover general seeds.

## Minimum and exact next value

Put n=R−1≥2, strip the source/sink wrapper, and write u for the resulting Dyck word of semilength n. An AB pair at positions i<j contributes 2^(j−i−1), plus one if adjacent, to H(u)−1. The minimum word u0=(AB)^n is the chord board. Its count is
```
H0(n) = 1+n+sum_(d=0)^(n−1) (n−d)4^d
      = (4^(n+1)+6n+5)/9.
```
Adding a cell swaps BA to AB. All old AB pairs survive as named pairs and their weights do not decrease: the moving B steps right, and the moving A steps left. The new adjacent pair contributes two. At most two old adjacency bonuses disappear; each lost bonus is compensated by at least one increase in that pair's geometric weight. Hence H strictly increases with inclusion.

The first cells immediately above the chord are indexed i=1,...,n−1, swapping B_i with A_(i+1) in u0. The new contribution two cancels the two discarded adjacency bonuses. The geometric increases from the old A's on the left and B's on the right are (4^i−1)/3 and (4^(n−i)−1)/3. Therefore the one-cell gap is
```
g_i = (4^i+4^(n−i)−2)/3.
```
Each first cell fits in the disk: its coordinates are (i+1,R−i), with both between 2 and R−1. The largest norm squared there is at most (R−1)^2+4≤R². Every nonempty extension contains a first cell, so the second distinct value is H0(n)+g_floor(n/2). Exactly one board attains it for even n, and two transpose boards do for odd n. The old [dyadic toothpick switch line](./k4-toothpick-chan-pak-and-signed-partner-read.md) independently has the same minimum expression; its one-sided switch increments are not the two-sided g_i.

## A finite central register at every bounded lower window

Fix T>0. Choose integer b≥1 with 4^b/3>T+1, put h=floor(n/2), k=h−b, and m=n−2k=2b+(n mod 2). For n sufficiently large, every board satisfying
```
0≤H−H0(n)≤T·4^h
```
has the exact form u=(AB)^k v (AB)^k with v Dyck of semilength m. Indeed the gap bound excludes every first-cell index i≤k or i≥n−k by the formula for g_i and strict monotonicity. Without those first cells each of the first k A's must be followed immediately by its B before the next A. Apply transposition (reverse and complement) for the last k pairs. Conversely every such padded v lies inside the disk for n large: added cells occur only in the translated central m×m box with each coordinate ≤ k+m, and 2(k+m)^2≤(n+1)^2 eventually for fixed m. Chord cells are already inside. Thus the disk is not needed to compute this lower window once the central width is selected.

For a finite word v of length L write
```
X(v)=sum_(v_j=A) 2^(L−1−j),   Y(v)=sum_(v_j=B) 2^j
```
with zero-based j, and let Δ denote the difference from v0=(AB)^m. Then
```
H((AB)^k v (AB)^k) − H0(n)
 = ΔH(v) + [2(4^k−1)/3]·Δ(X(v)+Y(v)).
```
The adjacent-pair correction is entirely internal: collar seams are BA or absent, and cross pairs between the two fixed collars depend on length, not on v. The geometric contribution of pairs from a left chunk to a right chunk is exactly X(left)Y(right). For a collar (AB)^k both registers equal 2(4^k−1)/3. This proves the displayed identity.

This gives an exact finite enumeration of the distinct counts AND their board multiplicities in each bounded rescaled window, by testing C_m central words. The two parity subsequences have locally finite limiting levels, with leading value (2/3)4^(−b)Δ(X+Y) and an explicit intercept ΔH−(2/3)Δ(X+Y). At a window endpoint equal to a leading level, keep the intercept to decide finite membership. Do not merge two central words merely because their leading coefficients agree. From the first-cell formula the first positive limit is 2/3 for even n and 5/3 for odd n. This microscopic statement, at scale 4^floor(n/2) in the unnormalized count, is distinct from the continuum lower tail obtained by taking radius to infinity first.

## Collatz address and archival transfers

For shortcut Collatz with A odd and B even, AB maps x to 1+(3/4)(x−1). Its k-fold prefix is legal precisely for x≡1 mod 4^k: necessity follows from endpoint integrality and odd numerator 3^k, and sufficiency from the successive integral iterates, each congruent to 1 mod 4 until the required prefix ends. For k≥1, x>1 necessarily first descends at step two: the first odd shortcut increases it, the following half gives (3x+1)/4<x. This is a constraint on the exact residue cylinders in the lower window, not a statement about arbitrary integer orbits. In particular increasing the radius does not open these windows to other starting residues.

- [Collatz carry and the chord–disk count](./chord-disk-catalan-loss-and-exact-collatz-descent.md) gives descent by the whole Dyck word. The lower-edge cutoff here instead fixes the *first hit* and prices the marked address.
- [Two-interface Gold collars](../05-knowledge/results/gold_four_collar_20261019.md) keep two endpoint statistics under arbitrary extension. Here the exact collar interaction is linear in X+Y, with a separate internal intercept, so the two-end statistics alone are not claimed to recover the board.
- [Golay unit seam and path leakage](../session212/cycle-spectrum/PORTS-AND-GOLAY.md) separates forward and reverse binary endpoint registers for Hamilton cycles versus paths. Here a reversible collar forces their sum to become the leading spectral observable; it does not turn the path model into the cycle construction.
- [Marked chord multiplication shells](./outer-chord-multiplication-shells-and-tournament-triangles.md) retain more than residue labels. Here one scalar locates deviations in a bounded central interval, but the independent ordered word is used for pointwise Collatz decoding.

## Replay

```js
const words=function*(n,s="",a=0,b=0){if(b===n){yield s;return}if(a<n)yield* words(n,s+"A",a+1,b);if(b<a)yield* words(n,s+"B",a,b+1)};
const H=s=>{let p=1n;for(let i=0;i<s.length;i++)if(s[i]==="A")for(let j=i+1;j<s.length;j++)if(s[j]==="B")p+=(1n<<BigInt(j-i-1))+BigInt(j===i+1);return p};
const XY=s=>[...s].reduce((c,x,j)=>c+(1n<<BigInt(x==="A"?s.length-1-j:j)),0n);
const min=n=>H("AB".repeat(n));
const ok=(s,n)=>{let i=0,j=1,R=n+1;for(const x of s){if(x==="B")j++;else if(++i*i+(R-j)**2>R*R)return false}return true};
let rows=[];
for(let n=2;n<=10;n++){
let hs=new Map;
for(const u of words(n))if(ok(u,n)){let g=H(u)-min(n);hs.set(g,1+(hs.get(g)||0));}
const gs=[...hs].filter(([g])=>g>0n).sort(([a],[b])=>a<b?-1:1);
let a=BigInt(n>>1),b=BigInt(n-(n>>1));if(gs[0][0]!==((4n**a)+(4n**b)-2n)/3n||gs[0][1]!==1+n%2)throw n;
rows.push([n,...gs.slice(0,4).map(([g,c])=>[String(g),c])]);
}
for(let m=0;m<=6;m++)for(const v of words(m))for(let k=0;k<=5;k++){
let s="AB".repeat(k)+v+"AB".repeat(k),v0="AB".repeat(m);
if(H(s)-min(m+2*k)!==H(v)-H(v0)+2n*(4n**BigInt(k)-1n)/3n*(XY(v)-XY(v0)))throw [m,k,v];
}
console.log(rows);
```
This checks all permitted boards through n=10 and the collar identity for all central words through m=6 with k≤5. The arguments above give the full range; neither Chan–Pak nor Collatz is claimed solved.
