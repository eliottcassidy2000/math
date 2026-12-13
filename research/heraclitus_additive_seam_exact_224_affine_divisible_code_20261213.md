# The unrestricted 64-row additive seam has minimum 224

This closes the [220–224 bracket](https://github.com/eliottcassidy2000/math/commit/3282cb271cdbf80f22b4c19dead0b5f7d2275fd0), using its exclusion of 52-error five-flats, the [optimal-half cross-cost](https://github.com/eliottcassidy2000/math/commit/40aa5ebdb77cf9f15ee801f1aac0b143a3a5d718), and the previously constructed 224-error pullback. The new step retains the two affine halves separately, not just their summed directional code. The final obstruction is Parseval on the simplex component of a short effective-length code. No exhaustive search is needed.

## 1. Directional and affine compression

Rows are x∈V=F₂⁶ with arbitrary covectors h_x. The bad bit of xy is 1+(h_x+h_y)(x+y). Let B be the number of bad pairs, e_v the number in direction v≠0, e_0=0, and D(x) the bad degree. Global error parity is even. If B<224 both affine halves of every nonzero normal a have at least 54 errors; write those counts as 54+2η_(a,b), b∈F₂, with η_(a,b) nonnegative integers. Write η_a=η_(a,0)+η_(a,1) and T=Σ_a η_a=(31B−6804)/2, since each pair lies in 31 affine hyperplanes and there are 126 halves.

Let H=Σ_x h_x, Q₀=Σ_x h_x(x) in F₂. Over the 32 pairs in direction v, XOR of the bad bits is H(v). At vertex x the degree parity is 1+Q₀+H(x): the constant contributes 63, the h_x term sums over all nonzero directions to zero, and the other terms are Σ_y h_y(x+y).

The directional excess bank has η_a copies of column a. Its word indexed by v has weight u_v=Σ_(a(v)=1) η_a. Walsh inversion gives for v≠0
```
e_v=B−216−u_v/8,     u_v≡8H(v) (mod 16).
```
Indeed a cut's two half counts sum to 108+2η_a, so the transform of e at a≠0 is 216−B+4η_a. Invert using Σ_(a≠0)(−1)^a(v)=−1 and the value B at zero, then apply directional parity. By appending eight copies of H if nonzero, this bank is 16-divisible, meaning all binary evaluations have weights divisible by 16. All its columns are nonzero.

For the affine bank put η_(a,b) copies of column (a,b) in V*×F₂, and let w_x be the weight at (x,1). Then
```
32D(x)=B+2(T−2w_x).
```
For each normal a the signed sum of degrees is twice the difference of the two half counts (crossing edges cancel), so this is vertex Fourier inversion. The sign agrees with the definition of w_x: each column has sign (−1)^(a(x)+b). Its weights at (x,0) are precisely u_x.

## 2. Exclude 220

Then T=8. If H=0 the directional bank is a nonempty 16-divisible code of length eight with no zero columns, impossible. Otherwise u_v is exactly 8 when H(v)=1 and zero when H(v)=0. All eight columns are H: they evaluate zero on ker H and are nonzero. Consequently the affine weights and D(x) are constant separately on the two H-halves. But their two degree values must sum to 2B/32=55/4, not an integer. This excludes 220.

## 3. At 222 the direction bank is a simplex plus one repeated point

Now T=39. If H=0, the bank would be 16-divisible of length 39. The average word weight over all evaluations is 39/2, so a weight-32 word exists. Restricting to the kernel of that word leaves length 7 at divisor 8, impossible. The restriction fact is elementary: the surviving weight for a word z is (wt(z)+wt(z+w)−wt(w))/2, where w is the chosen word.

Hence H≠0. Let C be the corrected directional bank, length 47, with at least eight copies of H. Its evaluation weights are 0,16,32. In particular any weight-32 evaluation leaves an 8-divisible effective-length-15 bank in its kernel. Such a bank has all 15 nonzero points of a four-space exactly once: all nonzero words have weight 8, so averaging over its effective rank gives 8(2^r−1)=15·2^(r−1), or r=4; Walsh inversion then forces uniform multiplicity one. Therefore every weight-32 evaluation must see every repeated column of C.

Let N₀ count zero evaluations among the 64 directions including zero. The length-47 average shows there are 30+N₀ weight-32 evaluations. Since these all see H, N₀ is either 1 or 2. No other point can repeat, since two distinct nonzero points are simultaneously seen by only 16 evaluations. On H=0 every nonzero evaluation has weight 16. If m is the multiplicity of H in C, summing weights over H=0 gives 16(47−m)=16(32−N₀), hence m=15+N₀.

* If N₀=1, H repeats 16 times and the 31 singleton columns form a full five-dimensional simplex not containing H. Indeed exactly one evaluation with H=1 has weight 16; it sees the repeated columns only, so all the distinct singleton columns constitute its full kernel.
* If N₀=2, H repeats 17 times and the 30 singleton columns are all nonzero points other than H of the effective five-space, by cardinality.

## 4. Neither simplex admits the required affine lift

At B=222 the affine equation reads w_x=75−8D(x). Using the degree parity, w_x≡3+8(Q₀+H(x)) mod 16. Append eight copies of (H,Q₀) and thirteen copies of the constant column (0,1) to the affine bank. Its weights at (x,1) are now all 0 mod16, and at (x,0) they were corrected by the same eight copies. After projecting off b and dropping the constants, the resulting bank is exactly C. Thus each known singleton point of C carries one affine bit, and the repeats of H carry a total of J one-bits for some 0≤J≤m. For an evaluation x in the affine chart let W(x) be the number of ones contributed by the singleton lifts. The divisibility condition is
```
13 + W(x) + (J if H(x)=0 else m−J) ≡ 0 (mod 16).
```

**H outside the simplex (m=16).** For each evaluation on the five-space the two H-values are both possible, with identical W. Thus J≡16−J mod16, so J=0,8,16. The allowed W residue is either 3 or 11 mod16. Across uniform evaluations on the five-space the 31 lifted singleton bits each have mean 1/2 and distinct bits are pairwise independent (the nonzero binary columns are distinct). Consequently W has mean 31/2 and variance 31/4. But in the residue 3 it is at least 7/2 away from its mean, and in residue 11 at least 9/2 away. Either square exceeds 31/4. Contradiction.

**H inside the simplex (m=17).** On each H-half every singleton bit is balanced, since its column is neither zero nor H. Thus the conditional mean of W on both halves is 15. Globally the variance is 30/4 by pairwise independence. The allowed residues W mod16 are r₀=3−J and r₁=J+2, with r₀+r₁≡5. For a residue r∈{0,…,14} the only values in [0,30] are r,r+16, and a mean of 15 forces conditional variance (15−r)(r+1)≥15. For residue 15 the only value is 15 and the variance is zero. If neither residue is 15, their average variance is at least 15. If one is 15, the other must be 6, giving average variance 63/2. Both contradict 30/4.

This excludes 222. Hence the known upper bound 224 is the exact unrestricted minimum, and averaging over affine six-flats yields bad-pair density at least 224/2016=1/9 in all larger ranks. This does not classify all 224-error seams.

## Explicit upper-bound witness and parallel proof

Using three-bit rows, one valid covector table in binary numerical order is (2,5,4,7,6,3,1,0). Its 28 comparisons are all good. In six dimensions project each row to its lower three bits and use the corresponding covector on those same three coordinates. Exactly the pairs within each of the eight fibers of size eight are bad: 8·binom(8,2)=224. An independent [anchored-groups proof](https://github.com/eliottcassidy2000/math/blob/3898b6f47885986a2c1e98fbb0c2fdb3612c9b90/research/littlewood_additive_seam_exact_64_by_anchored_groups_20261213.md) also obtains the minimum by excluding 54 in a five-flat; the affine-code proof here requires only the exclusion of 52.

```js
const witness=()=>{
 const par=x=>{let y=0;while(x){y^=1;x&=x-1;}return y;};const R=new Map;
 for(let x=0;x<8;x++)for(let y=x+1;y<8;y++){
  const d=BigInt(x^y);let m=(d<<BigInt(3*x))|(d<<BigInt(3*y)),b=1;
  while(m){const l=m&-m;if(!R.has(l)){R.set(l,[m,b]);break;}const [t,c]=R.get(l);m^=t;b^=c;}
  if(!m&&b)throw Error("inconsistent");
 }
 let v=0;
 for(let j=23;j>=0;j--){const k=1n<<BigInt(j);if(R.has(k)){const [m,b]=R.get(k);if(par(Number(m)&v)!==b)v|=1<<j;}}
 const h=Array.from({length:8},(_,j)=>(v>>(3*j))&7);
 for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)if(!par((h[i]^h[j])&(i^j)))throw Error();
 let B=0;for(let i=0;i<64;i++)for(let j=i+1;j<64;j++)if(!par((h[i&7]^h[j&7])&(i^j)))B++;
 return {h,B};
};
console.log(witness());
```
