# Ternary closure of the complete signed lexicographic three-gap spectrum

23 December 2026. Completes the remaining exception in [our b>=4 full signed-lex theorem](https://github.com/eliottcassidy2000/math/commit/b59e011ee87c1f43c656be230d316c8a6def6919). At **every radix b>=3 and even width r>=6**, sort i<=j<=k with i+j+k=r−3, then compare the first differing coordinate using odd before even, odd increasing, even decreasing. The earlier triple has strictly larger actual trace. No score calculation or residue scan is needed. Combined with [Euler's rank formulas](https://github.com/eliottcassidy2000/math/commit/586f7c3af9f9f424e9d821037cbd104605f7032c) and the whole-stratum separation, the complete even three-mark level set is now ranked and unranked at every radix, including ternary. The exceptional negative h_2 is retained rather than approximated away.

## 1. Exact ternary spectral brackets

Use normalized h_n, a, signed error epsilon_n=h_n−a, delta_n=|epsilon_n| as before, with b=3, C=10,K=5,L=5. In this radix
```
10.99217<rho<10.99218,  .0739<a<.0741,
1.36<h_1<1.37, −.249<h_2<−.248, .146<h_3<.147,
.056<h_4<.057, h_5<.079, h_6>.073.
```
Thus h_3<2a, h_1/rho<1/8, delta_1 in (1.28,1.30), delta_2 in (.321,.324), delta_3<.074, all h_n positive for n>=3. As before the two non-Perron roots are t rho and −s rho. The negative root lies in (−2.7,0), p(−2.7)<0<p(0), so s<1/4. For n>=1 every delta_(n+1)<delta_n/4: the even-to-odd ratio is <s, and the odd-to-even ratio is decreasing, with first ratio <1/4 equivalently 5a<h_1+4h_2. Using a<=h_9 proves this last inequality with the rational brackets. All bounds here are strict rational checks independent of width.

Exact replay (the interval endpoints are lo/D, hi/D):
```js
let lo=1099217n,hi=1099218n,D=100000n,g=[-6n,15n,-30n];
for(let i=3;i<10;i++)g.push(10n*g[i-1]+15n*g[i-2]-45n*g[i-3]);
let p=x=>x**3n-10n*x*x*D-15n*x*D*D+45n*D**3n;
if(!(p(lo)<0n&&p(hi)>0n))throw Error("root");
let ratio=15n*D*lo**11n-120n*D**2n*lo**9n*hi-5n*g[9]*D**9n*hi*lo**2n;
if(ratio<=0n)throw Error("ratio");
for(let [n,l,u,base] of [[1,136,137,100],[3,146,147,1000],[4,56,57,1000],[5,78,79,1000],[6,73,74,1000],[8,739,740,10000],[9,740,741,10000]]){
 let N=BigInt(n),B=BigInt(base);
 if(g[n]*D**N*B<=BigInt(l)*hi**N||g[n]*D**N*B>=BigInt(u)*lo**N)throw Error("bounds");
}
if(15n*D*D*8n>=lo**2n||30n*D**2n*1000n>=249n*lo**2n||30n*D**2n*1000n<=248n*hi**2n)throw Error("signed");
```
Even limits increase and odd limits decrease, so h_8<a<h_9 gives the stated a bounds. (No need to approximate the actual spectral coefficients.)

## 2. Row separation when the smallest gap is >=3

As previously, put M=r−2, J=sum h_n h_(M−n)−h_i h_j h_k/rho, J0=3a²−a³/rho. For m=min(i,j,k)>=3, all involved h_n are positive and <=h_3<2a. Thus the complementary bank costs <=6a delta_(2m+1)<=6a delta_m/256 and the cubic perturbation costs <(a/25)sum delta (since h_3²/rho<a/25). Using the exact expansion of J−J0, the main signed term is at least a(1−2/4)delta_m when m occurs once, stronger if repeated. In the once case sum delta<=1.5 delta_m. Consequently the sign is epsilon_m and
```
(2/5)a delta_m < |J−J0| < (16/5)a delta_m.
```
Same parity m changes by at least two, hence its delta changes by a factor >16, sufficient for strict ranking. The case m=2 is below all these even rows; the case m=1 above all these odd rows, as follows.

## 3. First gap 2 and 1: comparison across rows

Assume r>=10 (r=6,8 direct below). If exactly one gap is 2 and j,k>=3, their parity is opposite and h_j,h_k positive <=2a. The signed main sum is at most −a delta_2/2. The complementary bank costs at most
```
4a delta_2/4^6 + 4a delta_2/4^4 < .017a delta_2
```
because the other two gaps are at least 3 and 4, while the complement of either is >=6. The possibly positive cubic bonus is <=(a³+|h_2|h_jh_k)/rho <=17a³/rho<.03a delta_2, using delta_2>4a. Thus J−J0<−.45a delta_2. If two gaps are 2, the corresponding main term is <=−1.75a delta_2, the complementary bank costs <=.0625a delta_2, and the cubic bonus is <=a³/rho<.002a delta_2. Both cases are below all minima >=4 that are even, whose possible negative magnitude is <(16/5)a delta_4<.2a delta_2. Of course they are also below the positive minima >=3.

If min=1 with j,k>=3, then the signed main term is at least a(delta_1−2delta_3)>.0836. The complementary bank costs less than
```
1.37*1.30/4^6 + 2*.147*1.30/4^4 < .002.
```
Here the complement of gap 1 is >=7, and of the other two is >=5. The product perturbation is telescoped with the large h_1 first, so its actual absolute price is bounded by
```
[.147²*1.30 + .0741*.147*.074 + .0741²*.074]/10.99 < .003.
```
Thus J−J0>.078. If min=1,j=2,k even>=4, the main term is at least a(delta_1−delta_2−delta_k), and the first two complementary corrections are nonnegative by their named signs. The third costs at most a delta_4. The cubic correction is positive because h_2<0. Hence J−J0>a(1.28−.324−2*.324/16)>.067. If min=1,j=1 this is the proven global runner-up. All other minima >=3 can gain at most (16/5)a delta_3<.018 above J0, and minima 2 lose. So the first-gap rows are correctly placed, with zeros still to be handled.

## 4. Equal nonzero first gap

Fix i, remove its exact shared pair and common baseline 2a²−h_i a²/rho. The remaining difference is
```
a(epsilon_j+epsilon_k)
+h_j epsilon_(i+k+1)+h_k epsilon_(i+j+1)
− (h_i/rho)(h_j h_k−a²).
```
For i>=3,j>=i, the complementary cost <=4a delta_j/256 and product perturbation <=(a/25)(delta_j+delta_k). The first surviving signed gap has its intended sign, with magnitude between (2/3)a delta_j and (9/4)a delta_j. Same-parity ratio 1/16 separates them.

For i=1 and j>=3, the complementary cost <=4a delta_j/16=a delta_j/4, and product perturbation <=(a/4)(delta_j+delta_k), since h_1/rho<1/8 and h_3<2a. Then the residual has the sign of epsilon_j and magnitude between (3/16)a delta_j and (11/4)a delta_j. Again (11/4)/16<3/16. For j=2,k even>=4, the main term is at most −a delta_2; the possible positive complement uses h_2<0 and costs <=4a delta_2/4^4. The cubic bonus is at most (a/8)(delta_2+delta_k), by telescoping h_2 h_k−a²=−delta_2 h_k−a delta_k with 0<h_k<=a. Hence the residual is less than −.85a delta_2, below all even j>=4 by the earlier upper bound. j=1 is the known optimum.

For i=2,j>=3, the product correction costs <(a/20)(delta_j+delta_k), since |h_2|h_3/rho<a/20; complement <=4a delta_j/64. Residual sign is epsilon_j with magnitude between (5/8)a delta_j and (9/4)a delta_j. Same-parity ratio separates them. If j=2,k odd>=3, the main term <=−.75a delta_2, the complementary gain <=4a delta_2/4^4+2a delta_2/4^3=(3/64)a delta_2, and the cubic correction is nonpositive because h_2 h_k−a²<0 while h_i<0. It is thus below all larger even j, whose residual magnitude is <=(9/4)a delta_4, and below every odd j. This completes all rows with nonzero first gap.

## 5. The zero row and the two short widths

For i=0 remove common h_0 h_M, and put v=6/rho between .54 and .55. At r>=10, h_M>.073. The remainder is
```
Q(j,k)=h_j h_(k+1)+h_k h_(j+1)+v h_j h_k.
```
For j>=3, j,k positive with opposite parity, h_j,h_k<=h_3<2a, delta_j<=a. Subtract common (2+v)a²; the exact residual is
```
a(1+v)(epsilon_j+epsilon_k)+a(epsilon_(j+1)+epsilon_(k+1))
+epsilon_j epsilon_(k+1)+epsilon_k epsilon_(j+1)+v epsilon_j epsilon_k.
```
The signed first term has magnitude at least (1+.54)(3/4)a delta_j. The three correction groups cost <=(5/16+1/8+.55/4)a delta_j respectively in aggregate, using delta_k<=delta_j/4. Hence sign is epsilon_j and magnitude between a delta_j/2 and 3a delta_j. Same-parity ratio separates every j>=3.

For j=1, k even>=6, Q>1.36*.073−.075*.249+.54*1.36*.073>.134; all j>=3 have 0<Q<=2*.147*.079+.55*.147²<.036. For j=2,k odd>=5, Q<−.248*.073+.079*.147−.54*.248*.073<0; Q>−.249*.075−.55*.249*.079>−.03. For j=0, k odd>=7, Q<−6*.073+.079*1.37−.54*6*.073<−.56. Thus the zero row is strictly ranked with j1 at top, then the signed order among positive j>=3, then j2, then j0. This is exactly the signed comparator.

Every zero row has J<−.29: the common h_0 h_M<−.438, and even the largest Q (j1) is at most 1.37*.079−.073*.248+.55*1.37*.075<.147. In contrast any nonzero triple has at most two negative pair products (only h_2 negative, and its complement >=6 when two other gaps are >=1). So J>−2*.249*.075−1.37³/10.99>−.272. The rows are disjoint. For r=6,8 the exact scores after removing the common part, listed in the proposed decreasing order, are respectively
```
r6: (1,1,1):5400; (0,1,2):−3825; (0,0,3):−13995
r8: (1,1,3):369900; (1,2,2):124875; (0,1,4):−535725;
    (0,2,3):−794925; (0,0,5):−1809225.
```
This exhausts the short widths. Therefore the signed comparator is exact at every b>=3 and r even. The earlier integer replay through ternary width 200 is corroboration, not the proof.

The archive gives complementary sign-sensitive constructions: [Armstrong Pell one-sided empty fibers](https://github.com/eliottcassidy2000/math/blob/cdf1ca79bcac902657626e1721662ed69e4df606/research/armstrong-two-digit-carry-pell-one-sided-fibers.md) distinguish two orientations when a scalar count does not; [FCC/BCC metagraph leaf symmetry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-parity-fcc-bcc-metagraph-leaf-symmetry.md) separates a common site from a translation action; [isolated dyadic quota precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-isolated-dyadic-depth-binary-quotas.md) teaches why an exceptional low-index read cannot be removed by a high-depth aggregate. Here h_2<0 produces a finite family of real exception rows, each of which is now repaired without deleting the actual triple interaction. This is still independent of pi-specific approximation supply.
