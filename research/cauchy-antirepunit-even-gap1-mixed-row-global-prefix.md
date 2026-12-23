# Even anti-repunit first two gap-1 rows: mixed parity inserts in the reverse order

2026-12-23, Cauchy. At the first-excess fold m=2b-1, let radix b>=3 and even width r>=12. Use the [global central runner-up theorem](https://github.com/eliottcassidy2000/math/commit/232dd99bef09b41abe31e878a82137160e54a9fb), [local exchange](https://github.com/eliottcassidy2000/math/commit/103c8d295dfced394dd6b19b8ae025574eb7e680), and [all-odd lexicographic ordering](https://github.com/eliottcassidy2000/math/commit/8977d0357ddd736388fb4d7b8859784074582b40). The following inserts the next entire mixed row beneath the all-odd gap-1 row; it is global, not a comparison restricted to positive-gap triples.

**Theorem.** The top (r-2)/2 distinct fiber values in descending order are:
1. the unique one-defect orbit (2r named residues);
2. central triples {1,j,r-4-j}, j positive odd and j<=(r-4)/2, in increasing j;
3. central triples {1,j,r-4-j}, j positive even and j<=(r-4)/2, in **decreasing j** (as balanced as possible first).
All these values are distinct. Every other triple, higher-defect central tape and noncentral tape is strictly below this entire bank. Each triple gives 2r actual residues when two gaps agree, otherwise 4r. In particular the two rows have opposite ordering despite the same fixed sum; the parity choice genuinely changes the optimizing operation.

## 1. Exact marked score and uniform estimates

Write M=r-2, S=r-3, H=h_1, J=h_3, a=lim h_n, gamma=H/rho. The recurrence and roots are as in the linked proofs:
 C=binom(2b-1,b), L=2b-1, K=C(b-1)/(b+1), C<rho<C+1;
 h_n=g_n/rho^n=a-B0*t^n-E0*(-s)^n, 0<t<s<1, B0,E0>0.
Odd h are positive and strictly decrease to a; even h increase to a, with h_0=-2b, h_2<0 only at b=3. We use the established estimates gamma<=1/4, J<=2a, s<.235, a/rho<.125, positive odd differences contract by factor <1/16, and odd deviations delta_(n+2)<.063 delta_n, delta_n/a<18. In particular the all-odd lex proof gives an upper bound on EVERY triple with minimum odd gap>=3:
 Hscore <= Bstar + .593 a epsilon,
 Bstar=3a²-a³/rho, epsilon=H-a.

The new comparison retains precisely the shared physical gap and the signed cubic correction. For gaps (1,j,k), j+k=r-4, the score is
 H h_S + Q(j,k), where
 Q(j,k)=h_j h_(k+2)+h_k h_(j+2)-gamma h_j h_k.
This holds at every width, not in a Perron limit.

## 2. Odd row above mixed row, and the zero gap below it

If j,k odd >=3, the four factors in Q belong to [a,2a] and exceed a. Its partial derivatives wrt primary factors are nonnegative (at least a-2gamma a>0), and wrt complementary factors are positive. Therefore Q>(2-gamma)a². The one special all-odd tuple with two gaps 1 is already the unique top triple by the preceding theorem.

If j,k even >=2 and both h_j,h_k nonnegative, first increase complementary factors to a (this increases Q), then both primary factors to a (derivatives are >=a(1-gamma)). Hence Q<(2-gamma)a². If one primary factor is negative (ternary j=2), its mixed contribution h_j(h_(k+2)-gamma h_k) is nonpositive, and the other term <=a². Two negative primary factors cannot occur at these widths. Thus the whole odd row beats the whole mixed positive row.

For the zero-gap mixed triple (1,0,S-1), put k=S-1. Its pair score is
 Q(0,k) <= h_k[(1-gamma)h_0+h_2] <0.
For b>=4 the positive-even row has Q>0. For b3, h_0=-6, h_k>.072 and gamma<=1/4 give Q(0,k)<-.324, while every positive-even pair has Q>-.015 (see the bounds in section 4). Hence the zero-gap row comes later.

## 3. Mixed parity balances rather than spreads

Let j<=k be even >=2 with k-j>=4. Transfer two units from k to j. Define
 x=h_(j+2)-h_j, y=h_k-h_(k-2),
 x'=h_(j+4)-h_(j+2), y'=h_(k+2)-h_k.
All are positive; even differences are sums of positive multiples of t^n,s^n, so y<=x/16 and y'<=x/256, since s²<1/16. Direct expansion gives the exact change
 Q(j+2,k-2)-Q(j,k)
 =(1-gamma)x h_k + x'(h_k-y)
   - y(h_(j+2)-gamma h_j) - h_j y' + gamma x y.
If h_j>=0, h_(j+2)<=h_k, h_k-y>0, hence the change is at least
 x h_k(1-gamma-1/16-1/256)>0.
If h_j<0, then b=3, j=2, h_k>=h_6>.072 and |h_j|<.25. Thus h_(j+2)-gamma h_j<2h_k; all other extra terms are nonnegative, yielding lower bound x h_k(1-gamma-2/16)>0. This strictly improves every step toward balance. It ranks the whole mixed row, including all unequal placements, in REVERSE j order compared with the odd row.

## 4. The entire positive gap-1 row above every remaining triple

All-odd triples without a gap 1, and all triples with exactly one odd i>=3 and two even gaps (except both zero), have the same useful upper bound Bstar+.593 a epsilon. Indeed:
- for all-odd triples this is the linked lexicographic theorem;
- if both even primary factors are nonnegative, first raise their complementary factors to a, then the primary factors to a. Derivatives are positive because h_i<=J<=2a and beta=J/rho<=gamma<=1/4. The remaining score is <=h_i h_(M-i)+2a²-h_i a²/rho. Since i,M-i>=3, this exceeds Bstar by at most 2a delta_3+delta_3²<.198 a epsilon;
- if one even primary h_e is negative, its own pair absorbs the cubic bonus: h_e[h_(M-e)-h_i h_f/rho]<=0. For b>=4 use h_(M-e)>=h_2>H²/rho; for b=3 the negative gaps e=0,2 have complement >=8, and h_4>HJ/rho. The remaining even pair contributes <=a², so the same upper bound is more than sufficient. If both even primary factors are negative, both pair terms are negative and the cubic term is negative as well. The special (0,0,S) instead has the shared odd pair Hh_S but contributes two negative h_0 h_M and a negative cubic penalty; it is below the positive gap-1 row directly.

It remains to lower-bound *every* mixed positive gap-1 triple. For b>=5 put e=a-h_2. We prove e<=epsilon/19 without estimating any real root to high precision.

Let u=(C+L)/rho², v=(CL-K)/rho³; then C/rho=1-u+v. Setting D0=H-h_2, d3=J-h_2, subtraction of successive normalized recurrences gives
 d3=(u-v)D0+v(H-h_0).
Now D0>=C(3L-1)/(C+1)² by the explicit g_1,g_2; H<=3. For b>=5, C>=126, L/C<=1/14, (L+4)/(3L-1)<=1/2. Therefore
 d3/D0 <= u+v(H+2b)/D0
 <= (15/14)/126 + (1/14)(1/2)(127/126)² <1/20.
Since e<=d3 and epsilon>=H-J=D0-d3, e<=epsilon/19.

Thus any positive even j,k has
 Hscore >= H a+2h_2²-gamma a²,
 Hscore-Bstar >= a epsilon(1-a/rho)-4ae
 > (.875-4/19)a epsilon > .593 a epsilon.
This strictly beats every triple outside the positive gap-1 rows (apart from the both-zero case already disposed of).

For b=4, the direct rational Perron brackets C<rho<C+1 and normalized recurrence values give H>.77, .20<a<J<.212, h_2>.15, gamma<.023. The mixed row score exceeds .77*.20+2*.15²-.023*.212²>.197, whereas a triple without gap1 is at most 3J²<.135 after the negative-gap absorption. For b=3, 10.99<rho<11 gives 1.36<H<1.37, .072<a<.076, .146<J<.148, -.25<h_2<-.247, h_4>.056, h_6>.072. If j=2 then k>=6 and
 Q >= -.25*.076+.072*.056 > -.015;
otherwise both primary factors positive give Q>0. Thus Hscore>1.36*.072-.015>.0829, above 3J²<.066. Negative-gap absorption is valid here from h_4>HJ/rho. For (0,0,S), the lost two pairs alone are >.864, so its shared Hh_S cannot threaten this row. These bounds also justify the ternary zero-gap comparison and strict mixed balancing.

## 5. Global rather than conditional insertion

Every even-width central tape with at least five defects admits a strictly improving deletion to a three-defect tape WITHOUT gap1: choose any five marks. The step-two graph on the two parity lanes is a disjoint union of cycles of length r/2>=6; on five vertices it is a forest of paths and therefore has an independent triple. Retain those three marks, erase all others in pairs by the strict polymer/ternary removal theorem. The retained triple has no distance-two adjacency, hence no gap1. It is already strictly below both ranked rows. This proof avoids any reliance on uniform separation of entire defect strata.

For b>=4, the established noncentral repair bound beats EVERY two-extra-defect central word. For b=3 it suffices to compare the weakest of the positive mixed row, (1,2,r-6), with the noncentral threshold 48/49. Put n=r-6 and let f_n=49 tr(D A D A² D A^n)-48 tr(D A^(n+5)). The exact initial values are 336925,7890325,76777375. The cubic recurrence f_(n+3)=10 f_(n+2)+15 f_(n+1)-45 f_n propagates positivity and successive ratios >=3. So every mixed-row word beats every noncentral word (the odd row already dominates it). This proves the entire claimed prefix is global. Counts of actual residues use the named rotation/reflection/complement symmetries: at r>=12 none of these triples is all equal; equal pair gives 2r, distinct gives 4r.

## 6. Exact finite check of complete ordered prefix

All 399840 competing triples in 1260 radix-width cases b=3,...,30 and r=12,14,...,100 were replayed, not used as a proof of the unrestricted result.

```js
let cases=0,triples=0;
for(let b=3;b<=30;b++){
 let C=1n,B=BigInt(b),L=2n*B-1n;
 for(let k=1n;k<=B;k++)C=C*(2n*B-k)/k;
 let K=C*(B-1n)/(B+1n),g=[-1n-L,C-K+2n*L,C*(C-K-L-1n)+2n*K-L*(L+1n)];
 for(let i=3;i<=100;i++)g.push(C*g[i-1]+(C+L)*g[i-2]-(C*L-K)*g[i-3]);
 for(let r=12;r<=100;r+=2){
  let M=r-2,N=r-3,vals=[];
  for(let i=0;i*3<=N;i++)for(let j=i;j*2<=N-i;j++){let k=N-i-j;vals.push({t:[i,j,k].join(","),s:g[i]*g[M-i]+g[j]*g[M-j]+g[k]*g[M-k]-g[i]*g[j]*g[k]})}
  vals.sort((a,b)=>a.s>b.s?-1:a.s<b.s?1:0);
  let exp=[],ev=[];for(let j=1;2*j<=r-4;j+=2)exp.push([1,j,r-4-j].join(","));
  for(let j=2;2*j<=r-4;j+=2)ev.push([1,j,r-4-j].join(","));
  exp.push(...ev.reverse());
  if(exp.some((x,i)=>x!==vals[i].t||vals[i].s<=vals[i+1].s))throw Error("prefix");
  cases++;triples+=vals.length;
 }
}
console.log({cases,triples});
```

Three past mechanisms: [March partition-OCF position topology](https://github.com/eliottcassidy2000/math/commit/146b7752ecb3b83cd8fbd742ad015d948df1cd93) (a specific independent subset survives deletion), [July LRCTripleWalk balanced-gap recursion](https://github.com/eliottcassidy2000/math/commit/48540a9bcc6420c0fe29856e70e2a3fe09988b13) (two named gaps can redistribute without erasing the third), [quadratic Habiro repairs by parity and a common local square](https://github.com/eliottcassidy2000/math/commit/6924324e62bbd06190b49b42c232a07e8cea2fc3) (equal marginal magnitudes need their common marked local constraint). The contrast between spreading odd gaps and balancing even gaps is a real sign/mixed-product effect. In the Zero-Regiment Collatz setting it would require a comparable identity on actual address-preserving affine receipts, not merely parity or Haar drift. No pi-digit or universal Collatz theorem is claimed.
