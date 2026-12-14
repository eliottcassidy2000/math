# Hart's multiplier ceiling trades exactly against the midpoint budget

The [square-root worst-case barrier](https://github.com/eliottcassidy2000/math/blob/471b3999f7d9810101824d73602acdef19ab4914/research/gilbreath_balanced_semiprime_worst_case_multiplier_square_root_barrier.md) holds with any fixed number of extra square-center probes. Here the budget may **grow**, and the nearly equal factor regime has an exact smallest multiplier, including its first correction below the parity jump. Neither result assumes the long Gilbreath fold selects these products.

For an odd semiprime n=qr and integer L≥1, test at a multiplier k the L consecutive integer centers starting at ceil(sqrt(kn)). Each square hit must return a proper gcd with n to count. The question is the **smallest k with a hit**, not how many multipliers one needs to check in an implementation of [Hart's algorithm](https://wrap.warwick.ac.uk/id/eprint/54707/).

## The exact diagonal jump

Let q≤r be odd primes, Δ=r−q, and c=(q+r)/2−sqrt(qr). If c<L, then k=1 is already enough. For the other side take q→∞ and L=o(q), with Δ≍sqrt(qL), and assume c≥L. Constants in the comparable-scale condition are fixed. Then, for all sufficiently large q uniformly in this regime, the exact smallest multiplier is

    k_min = v*(v+2),    v = floor(v_−)+1,

where v_− is the smaller real root of

    Δ² v² − 4[qΔ + L(q+r)] v + 4(q−L)² = 0.

In particular in this band k_min ∼ 4q²/Δ². For fixed L and γ=Δ/sqrt(q) in a compact positive band on this side, expansion gives

    k_min = (4/γ²)q − (16 sqrt(L)/γ^(5/2)) q^(3/4) + O(q^(1/2)).

The leading factor 4 records the **smallest allowed difference of multiplier factors, two**, not a larger artificial even-multiplier family.

**Proof.** The ordinary factor split q,r has integer midpoint with deficit c, and an integer midpoint M passes the L-center budget exactly when M−sqrt(kn)<L. For c≥L the formula c=Δ²/[4((q+r)/2+sqrt(qr))] implies Δ²≥8qL. Choose v₀=ceil(2q/Δ), and split k₀n into (v₀+2)q and v₀r. They have the same parity, midpoint M₀≍q²/Δ, and displacement at most Δ. The midpoint deficit is O(Δ³/q²)=o(L), so this is a proper hit. Also k₀≈4q²/Δ²≤q/(2L) up to a vanishing relative error, so k₀<q.

Every possible smaller k therefore has no prime factor q or r. Any proper-gcd split of kn must assign q and r to different sides, written uq and vr, with u≡v mod 2. With M≤sqrt(k₀n)+L=O(q²/Δ) we have

    |uq−vr|² = 4(M²−kn) < 8LM = O(Lq²/Δ)=o(q²).

Thus u<v is impossible, and u=v also fails since its midpoint deficit is u c≥L. If u−v≥4, then (u−v)q−vΔ=o(q) forces v≥(4−o(1))q/Δ, making k>k₀. This leaves u=v+2. The resulting midpoint is q+v(q+r)/2. Squaring (M−L)<sqrt(v(v+2)qr) is legitimate since M≥q>L, and gives exactly the strict quadratic inequality above. The interval is nonempty and contains v₀, so floor(v_−)+1 is its least positive integer. Expanding the quadratic around 2q/Δ gives a displacement −4sqrt(L)γ^(−3/2)q^(1/4)+O(1) when L is fixed; the integer rounding affects k only at O(sqrt(q)). No other factor split in the tested range can escape the parity constraint.

## Sharp growing-budget worst case

Let Y=sqrt(X) and 1≤L=o(Y). On X≤n≤2X in any fixed balanced range c₀Y≤q≤r≤C₀Y, every input has a proper hit with

    k ≤ C Y/L.

Indeed use Dirichlet at denominator limit B=ceil(C₁ sqrt(Y/L)); take positive u,v bounded by O(B) with |u−vr/q|≤1/B. The split (2uq,2vr) uses k=4uv and midpoint a=uq+vr≫Y, with squared half-displacement O(Y²/B²). Choose C₁ large so that squared displacement is <2aL−L². This gives the required center and a proper gcd (the multipliers are o(q), also when q=r).

Conversely there are ≫ X^(3/4) sqrt(L)/(log X)² distinct products in [X,2X] requiring k≥c₁Y/L, with c₁ independent of L. Take q,r∈[Y,1.1Y] at distances between A sqrt(YL) and B' sqrt(YL), for a sufficiently large fixed A and then a larger fixed B'. The exact diagonal jump there gives the claimed lower bound as c≥L. For abundance, partition [Y,1.1Y] into O(Y/(B' sqrt(YL))) intervals of length at most B' sqrt(YL), then use the prime number theorem and Cauchy–Schwarz for within-cell pairs. Delete gaps shorter than A sqrt(YL) via [Montgomery–Vaughan Brun–Titchmarsh](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=12), summed over the lower endpoint. The logarithm of either interval length is comparable to log Y uniformly, and choosing B' large compared with A leaves ≫ Y sqrt(YL)/log²Y distinct pairs. Unique factorization prevents duplicated products. Thus the worst-case **multiplier ceiling times midpoint budget** is of order sqrt(X) in this model. Trying all the pairs (k,center) is one use of the bound, but neither this proof nor the exact formula—which uses the unknown factors—gives an optimal algorithm to find a hit.

The old [sevenfold twin seam](https://github.com/eliottcassidy2000/math/blob/a2af0558dd38d2f20b62305e5406a3c0fba0f339/05-knowledge/results/chanpak_changed_contacts_20261117/TWIN_SEAM.md) keeps the common midpoint and the displacement separate; its finite geometric path is not a monotone path. Here the separate displacement and the integrality of the midpoint are both necessary: merging them would falsely allow the cheaper odd difference u−v=1. This is a comparison of proof moves, not a transfer of tournament counts. The result strengthens the worst-case arithmetic barrier alongside [the fitted-bank holdout](https://github.com/eliottcassidy2000/math/blob/82956535bcc21e0eac9f0b7df0fc4398814050c4/research/gilbreath_hart_54_multiplier_exact_19_cover_and_holdout_20261214.md); no actual hot-mark density or prime-wall bound follows.

## The sharp normalized worst-case constant is one half

The concurrent [growing-midpoint order bound](https://github.com/eliottcassidy2000/math/blob/7fa4ced9990f540d2dd649b3d44b5e2dbd32feef/research/gilbreath_balanced_semiprime_worst_case_multiplier_square_root_barrier.md#sharp-tradeoff-with-a-growing-midpoint-allowance) gets the same two-parameter scale, and [Gauss's rational-neck result](https://github.com/eliottcassidy2000/math/blob/f9a06cdfb51dc860e4ed5b8454f7580cf2416d33/research/gilbreath_hart_rational_neck_exact_first_multiplier_20261214.md) identifies exact first-center lines near fixed rational ratios. Combining the parity line with a uniform Dirichlet reduction gives the sharp multiplier **constant**, not just the exponent. For fixed 0<c₀<1<C₀ and any L=L(X)≥1 with L=o(sqrt(X)), on the balanced domain in [X,2X],

    max_n [ L k_min(n,L) / sqrt(n) ] = 1/2 + o(1).

The upper bound also holds on any fixed compact balanced ratio range. The lower bound requires the domain to contain factor pairs near the diagonal with q,r slightly above sqrt(X), as the stated range does.

**Upper bound: only finitely many near-rational regions matter.** Put ρ=r/q≥1 and ε=sqrt(L/q), so ε→0 uniformly. A reduced rational A/B with multiplier sides tA,tB can use t=1 when A,B are both odd and t=2 otherwise. Take Dirichlet at denominator limit floor(c/ε) with fixed c small enough for the balanced range. These sides give a multiplier below (1/3)sqrt(n)/L by choice of c. Dirichlet also gives |ρ−A/B|≤O(ε/B). If B exceeds a sufficiently large fixed constant, this estimate already passes the center test: in the squared displacement inequality the error is O(Lq), with a constant depending on c, whereas the available right-hand side is ≫LqB. Hence in any instance not covered this way, ρ=A/B+δ with A,B in a fixed finite family and δ=O(ε).

If the straight split (tA)q,(tB)r passes, k=t²AB is fixed, and its normalized cost tends to zero. Otherwise the exact midpoint inequality implies

    |δ| ≥ (1−o(1)) sqrt(8ρ/(tB)) ε.

Indeed its squared displacement is q²t²B²δ², and its midpoint is (1+o(1))tBρq. On the parity-compatible line for the next split take Bu−Av equal to sign(δ)·d₀, where d₀=2 if both A,B are odd, and d₀=1 otherwise. Such solutions with u≡v mod 2 exist by Bézout; v ranges over a progression of step at most 2B. Choose v within O(B) of d₀/(B|δ|); then u−ρv=O(B|δ|), and v≈1/ε. The squared displacement again costs O(Lq), but the allowed budget is ≫Lqv, so this candidate passes. Both u and v are o(q), giving a proper gcd. Its normalized cost satisfies

    k L / sqrt(n) ≤ (1+o(1)) t d₀²/(8 sqrt(AB)).

This is at most 1/2, since t d₀² equals 4 in the odd–odd case and 2 in the opposite-parity case. The upper constant is approached only at the rational 1:1 among this finite set; the o(1) is uniform.

**Lower bound: primes immediately beyond the diagonal jump.** Fix η>0 small. In a fixed short relative interval just above Y=sqrt(X), choose pairs with Δ/sqrt(qL) between sqrt(8)+η and sqrt(8)+2η. Such pairs occur in number ≫_η Y sqrt(YL)/log²Y in every large dyadic interval. Here is a way to guarantee the narrow band rather than just a wide constant band. Take two disjoint sliding intervals of length H=c_η sqrt(YL), with starts separated by a suitable constant multiple of sqrt(YL). Restrict the starts to a short relative subinterval above Y so all cross gaps lie in the desired normalized band and all products lie in [X,2X]. The [almost-all short-interval prime number theorem](https://matwbn.icm.edu.pl/ksiazki/aa/aa84/aa8432.pdf) gives ≫H/log Y primes in each interval for all but o(Y) of those starts (the two exceptional sets can be unioned after translation). Integrate the product of prime counts over starts; each pair is counted on a set of length at most H. This gives the asserted lower count. Since H≫sqrt(Y), this does not require a prime-pair conjecture. Here c≥L, and the exact diagonal formula gives normalized cost at least 4/(sqrt(8)+2η)²−o(1). Let η↓0 to obtain 1/2. Thus there is a sharp constant in the unrestricted balanced **size** tradeoff, still not a uniform fixed probe bank or a proof controlling genuine selected hot marks.

## Exact controls

The independent literal square tests below exhaust each k up to the formula's hit on 216 actual prime pairs, 72 already on the diagonal branch. For q=10007, test examples at budgets L=1,2,4,8,16,32 return multipliers 2024,1023,528,255,143,63, respectively (with different r). Computed square and multiplier products in this replay lie below 2^53, and integer comparisons around the square root check the search boundaries.

~~~js
const isPrime=n=>{if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;};
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
function predicted(q,r,L){
 const n=q*r,d=r-q,m=(q+r)/2;
 if((m-L)**2<n)return [1,0];
 for(let v=1;v<=Math.ceil(2*q/d);v++){
  const k=v*(v+2),z=((v+2)*q+v*r)/2;
  if(z-L>0&&(z-L)**2<k*n&&k<q)return [k,v];
 }
 throw Error("no candidate");
}
function actual(q,r,L,K){
 const n=q*r;
 for(let k=1;k<=K;k++){
  const V=k*n;let m=Math.floor(Math.sqrt(V));
  while((m+1)**2<=V)m++;while(m*m>V)m--;
  if(m*m<V)m++;
  for(let j=0;j<L;j++){
   const a=m+j,b=Math.floor(Math.sqrt(a*a-V));
   if(b*b!==a*a-V)continue;
   const g=gcd(n,a-b),h=gcd(n,a+b);
   if((g>1&&g<n)||(h>1&&h<n))return k;
  }
 }return null;
}
function fixtures(){
 let rows=[],examples=[];
 for(const L of [1,2,4,8,16,32]){
  let n=0,diag=0,first=null;
  for(let q=10007;q<30000&&n<36;q+=2){
   if(!isPrime(q))continue;
   for(const C of [2,4,7]){
    let r=q+Math.floor(C*Math.sqrt(q*L));while(!isPrime(r))r++;
    const [k,v]=predicted(q,r,L);if(actual(q,r,L,k)!==k)throw Error([q,r,L,k]);
    n++;if(k===1)diag++;else if(!first)first={q,r,L,k,v};
   }
  }
  rows.push([L,n,diag]);examples.push(first);
 }return {rows,examples};
}
const V=fixtures();
if(JSON.stringify(V.rows)!=="[[1,36,12],[2,36,12],[4,36,12],[8,36,12],[16,36,12],[32,36,12]]"||V.examples.map(x=>x.k).join()!=='2024,1023,528,255,143,63')
 throw Error(JSON.stringify(V));
~~~
