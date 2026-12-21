# All one-apex widths reduce to two: exact endpoint-gap census in linear-log time

Builds on [Euler's shorter-chain overlap](https://github.com/eliottcassidy2000/math/blob/cdfb3e9033a55f2dfc1aa8e4194dacfb10e784f3/research/euler-chan-pak-overlap-mirror-endpoint-gap.md). The gap of the larger mirror is not just an arbitrary chart: **every** one-apex tournament at any size that hits its interior must reduce to the single shorter chain. Then a monotone Ferrers carry algorithm enumerates the entire interior spectrum through N=2^20.

## 1. Width theorem

For a binary chain word b, Q(b)=Σ_(i<j)b_i(1−b_j)w(j−i), w(d)=2^max(0,d−2), H=1+2Q. Delete leading zeroes and trailing ones: Q stays fixed, because neither makes inversions. Every word with Q>0 thus has a reduced width m with first bit1 and last bit0.

For m=2s≥6, the smallest and next distinct Q are
```
min = 2^(2s−3)+2^(s−1), next = min+2^(s−3).
```
For m=2s+1≥7 they are
```
min = 2^(2s−2)+3·2^(s−2), next = min+3·2^(s−3).
```
Indeed the forced endpoint pair contributes w(m−1). Each internal vertex contributes either w(i) (if zero) or w(m−1−i) (if one) to its endpoint interactions. All interior inversion contributions are nonnegative. The minimum chooses the cheaper endpoint for each vertex, forming an interior block of zeroes followed by ones. At odd width the central bit ties. Any other interior configuration must incur at least the least positive endpoint difference, given above by the two central neighboring radii; flipping the nearest bit preserves the interior block form and attains this difference. This proves the sharp next value for the *entire* spanning width, not only a mirror subset.

For maximum, swapping adjacent 01 to 10 always increases Q: the pair itself gains 1, and contributions from every earlier one and later zero are nondecreasing (w is nondecreasing). Thus with a ones and m−a zeroes the optimum is the two-block word, with Q=((2^a−1)(2^(m−a)−1)+1)/2. Maximizing at balanced a gives
```
max = 2^(m−1)−2^(floor(m/2)−1)−2^(ceil(m/2)−1)+1.
```
In particular 2^(m−3)≤Q<2^(m−1) for m≥3. Hence if 2^k≤Q<2^(k+1) and k≥2, the only possible reduced widths are k+2 and k+3. Arbitrarily long extra chain lengths give no additional count possibilities (they are merely disposable ends).

## 2. Complete endpoint-gap chart

Let N=2^r, r≥5. The open Hamilton-count interval between 2N²+3N+1 and 2N²+9N/2+1 corresponds to Q=N²+v, with 3N/2<v<9N/4. By the width theorem only m=2r+2 or 2r+3 can occur; width 2r+3 has exactly the claimed endpoint gap and cannot enter its interior. So every one-apex realization has reduced width **2r+2**.

At this shorter width use complement-reversal (which preserves Q), to arrange the second bit as zero unless the second bit is 1 and the penultimate bit 0. In that exceptional case the leading two ones and trailing two zeroes alone contribute 9N²/8, exceeding N²+9N/4 for r≥5. Therefore every count in the gap has a representative with second bit0.

Set M=N/2. At center r+1 choose singleton z∈{0,1}; choose left and right radii a+1 by independent masks x,y∈[0,M). Let R be reversal of r−1 bits, and J the within-shore pair-weight function from the prior asymmetric mirror paper. Exact expansion of all linear, across-shore and center terms yields
```
v=f_z(x,y)=N(x−y)−R(x)+R(y)−xy−J(x)−J(y)
           −z(ceil(x/2)+ceil(y/2)).
```
The linear coefficient for left bit a is N2^a−2^(r−2−a); its mirror is the negative. Across the shores the distance a+b+2 gives weight2^(a+b), and the center weight is 2^(a−1) with the a=0 exception. This proves the identity and the chart's global completeness for one-apex counts in the interval.

## 3. Exact monotone compiler for every y

Here J(2u)=J(u), J(2u+1)=J(u)+ceil(u/2). For even x, J(x+1)−J(x)=ceil(x/4)≤N/8; for odd x the increment is nonpositive. The latter follows from the earlier mirror gap formula D(x+1)−D(x)=1+3u+(u mod2), u=floor(x/2^(ν2(x+1)+1)), together with D(x)=ceil(x²/2)+2J(x). For odd x≥5, 1+3u+(u mod2)≤2+3(x−1)/4≤x, the increment of ceil(x²/2); x=1,3 are direct.

When x is even, R(x+1)−R(x)=N/4; for odd x the reversal jump is negative. Therefore for every y<M and singleton z,
```
f_z(x+1,y)−f_z(x,y) ≥ N/8.
```
For even x use N−y−N/4−N/8−1≥N/8; for odd x the reversal and J jumps have the helpful sign. Each y,z pair consequently admits at most six integer x values inside the open interval of width 3N/4. Find the first via binary search, then scan at most six. Total work O(N log N), memory O(N), no search over larger tournaments. The direct full word enumeration through r=11 agrees with the reduced chart; this extends exact all-one-apex census by nine doublings.

| r | interior odd values | attained by any one-apex width | number of parameter triples | longest missing run |
|---:|---:|---:|---:|---:|
| 11 | 1535 | 755 | 1256 | 8 |
| 12 | 3071 | 1549 | 2553 | 10 |
| 13 | 6143 | 3109 | 4989 | 11 |
| 14 | 12287 | 6196 | 10068 | 16 |
| 15 | 24575 | 12233 | 19885 | 13 |
| 16 | 49151 | 24549 | 39852 | 17 |
| 17 | 98303 | 49205 | 79837 | 15 |
| 18 | 196607 | 98407 | 159680 | 18 |
| 19 | 393215 | 196251 | 318315 | 18 |
| 20 | 786431 | 393514 | 638912 | 17 |

At r=20, exactly 393,514 of 786,431 odd counts in the gap are achievable in any one-apex tournament; 392,917 are not. The observed coverage is close to one half, but no asymptotic density assertion is made. It is now meaningful to analyze the other half by the next feedback-apex class rather than keep searching one-apex widths or lose the carry information.

```js
for(let r=11;r<=20;r++){
 let N=2**r,M=N/2,rev=new Int32Array(M),J=new Int32Array(M);
 for(let x=1;x<M;x++){let u=x>>1;rev[x]=rev[u]/2+(x&1)*M/2;J[x]=J[u]+(x&1)*Math.ceil(u/2)}
 let L=3*N/2,U=9*N/4,seen=new Uint8Array(U-L-1),samples=0;
 for(let y=0;y<M;y++)for(let z=0;z<=1;z++){
  let f=x=>N*(x-y)-rev[x]+rev[y]-x*y-J[x]-J[y]-z*(Math.ceil(x/2)+Math.ceil(y/2));
  let a=0,b=M;while(a<b){let h=(a+b)>>1;if(f(h)<=L)a=h+1;else b=h}
  for(let x=a;x<M;x++){let v=f(x);if(v>=U)break;seen[v-L-1]=1;samples++}
 }
 let cnt=0,run=0,maxgap=0;
 for(let v of seen){if(v){cnt++;maxgap=Math.max(maxgap,run);run=0}else run++}
 console.log(r,seen.length,cnt,samples,Math.max(maxgap,run));
}
```

Archive dictionary: the odd/even tournament metagraph distinction is literally the presence of a single free central mark; the 1/8 modular wedge becomes the sharp minimum positive monotone step in the shorter chart; and the square-sum threshold transition is obtained from competing endpoint distances, like switching a marked square-sum edge at its nearest legal radius. The 2-width law is the natural dyadic analogue of the old finite Ferrers/Zeckendorf carry chambers. No claim about unrestricted Chan–Pak follows from exclusion in this class.
