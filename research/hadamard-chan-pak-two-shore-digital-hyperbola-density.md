# Two-shore Chan–Pak witness census: two-term digital hyperbola law and finite partner threshold

2026-12-23. Riemann's [fixed-partner density obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797986615042499) gives the count of witnesses for one named shore and shows that all-modulus coverage alone is not integer coverage. Allow BOTH shores to vary, using the same exact strong single-seam construction of [792a090](https://github.com/eliottcassidy2000/math/commit/792a090841a7b873f36677558de5208b26b558ac). A shore is indexed by any p>=2 (its even binary integer B=2p). The marked counts are h_p=1+2Q(2p), l_p=1+2p, and H(p,q)=h_p h_q+l_p l_q-1. We prove a two-term asymptotic for ordered witnesses with H<=X:
  N(X) = c X log X + d X + O(X^(3/4)),
where
  c = integral_[1,2]^2 1/(4+uv) du dv = .161538915...,
  d = 2kappa - integral_[1,2]^2 [1+log(4+uv)]/(4+uv) du dv = approximately -.719376...
and kappa is the convergent marked harmonic correction below. Numerics are illustrative; constants are exactly specified by integrals and a convergent series. Counts are witnesses (collisions included), not distinct attainable odd integers.

A separate conclusion: no bank of 47 or fewer fixed partners can cover all sufficiently large odd integers with this construction, even allowing unrestricted variable shores; 48 is the first bank size whose witness-density sum even reaches 1/2. No claim that 48 actually covers all values.

## 1. Exact binary address and uniform one-shore estimate
Define radical inverse eta(p)=sum_j p_j 2^(-j-1). For every zero bit j of B=2p, its contribution to Q is floor(B/2^(j+2))+bit_(j+1)(B), directly summing the weights 2^max(0,i-j-2) over higher one bits. The leading infinite geometric sum over positions is p; excluding the one bits subtracts p eta(p)/2. The number of floor/near-neighbor corrections is O(log(p+1)). Thus uniformly
  h_p=p(2-eta(p))+O(log(p+1)), l_p=2p+1.
Exact h_p,l_p are still used to count; eta approximates them with a controlled error. The exact simple lower bound h_p>=p+1 follows from the contribution of the last zero alone, and h_p<=l_p from the isolated-one maximum.

For fixed p let v_p=l_p/h_p in [1,2) and T=X/h_p. Then
  H(p,q)/h_p=q(2+2v_p-eta(q))+O(log(q+1))
uniformly in both shores. Define
  w_p=1/h_p * log[(2l_p+2h_p)/(2l_p+h_p)].
Count q>=2 with H<=X by splitting the q addresses on their lowest k binary bits, B0=2^k. In each progression eta(q) is confined to a single cell of width 1/B0. The threshold for q lies in an interval of width O(T/B0+log(T+2)); since the progression has spacing B0, the combined error over all cells is O(T/B0+B0+log(T+2)). The same amount bounds Riemann-sum error for the Lipschitz inverse coefficient. Choose B0 comparable to sqrt(T) to obtain the uniform estimate
  count_q = X w_p + O(sqrt(T)+1).
For a truncated q<=Y, the corresponding estimate replaces X w_p by
  integral_0^1 min(Y, X/[h_p(2+2v_p-u)]) du.
If T is much greater than Y, both the actual and approximate thresholds exceed Y everywhere and the error is O(1); in the application p<=Y=sqrt(X/5)+O(1), T>=constant*Y, and otherwise T=O(Y), so the truncated error is uniformly O(sqrt(Y)+log(Y+2)).

## 2. Harmonic coefficient and digital discrepancy
Let C(u,v)=4+(2-u)(2-v), f(u)= integral_0^1 1/C(u,v) dv, c=integral_0^1 f(u)du. The address approximation above implies
  w_p=f(eta(p))/p + O(log(p+1)/p^2).
In any dyadic aligned block of length 2^k, the eta values hit each width-2^-k interval once, so a Lipschitz function has total discrepancy O(1) on the block. Decomposing an arbitrary prefix into O(log Y) such blocks gives sum_(p<=Y)(f(eta(p))-c)=O(log(Y+2)). Summation by parts now proves convergence of
  kappa = c(gamma-1) + sum_(p>=2) (w_p-c/p)
and exact truncation
  sum_(2<=p<=Y) w_p = c log Y + kappa + O(log Y/Y).
The series need not converge absolutely in its radical-inverse component; the indicated increasing p order is part of the definition. The asymptotic approximation and the discrepancy estimate justify that order.

## 3. Marked two-dimensional hyperbola
H(p,q)>5pq for all p,q>=2 from the exact lower h_p>=p+1, l_p=2p+1. Set Y=floor(sqrt(X/5)). Every witness has p<=Y or q<=Y. Thus
  N(X)=2 sum_(p=2)^Y count_q(H<=X) - count_(p,q<=Y)(H<=X).
The first term is 2X[c log Y+kappa]+O(X^(3/4)), since h_p>=p+1 and sum_(p<=Y) sqrt(X/p)=O(X^(3/4)); the harmonic truncation O(sqrt X log X) also fits.

For the square overlap, apply the truncated estimate in Section 1 at every p<=Y. Replacement of h_p,l_p by their digital approximation costs O(log X) per p when p is comparable to sqrt X. Smaller p (below a fixed positive fraction of sqrt X) has both thresholds above Y and therefore no error except the harmless endpoint count. It follows that the overlap equals
  sqrt(X) sum_(p<=Y) F(p/sqrt(X),eta(p)) + O(X^(3/4)),
where y=1/sqrt(5) and
  F(s,u)= integral_0^1 min(y,1/[s C(u,v)])dv.
The function F is Lipschitz on the compact rectangle s in [0,y], u in [0,1], extending constantly to s=0 because the threshold then saturates. The floor in Y or shifting the first index from 1 to 2 contributes O(sqrt X). For a quantitative diagonal Riemann sum, again partition p by its lowest k bits. In each progression, replace eta by the corresponding cell endpoint, then sum F over the s mesh of spacing 2^k/sqrt X. The total error in the unscaled sum is O(sqrt X/2^k+2^k); choose 2^k comparable to X^1/4. This proves overlap = X A + O(X^(3/4)), with
  A= integral_[0,1]^2 measure{(s,t) in [0,y]^2: st C(u,v)<=1} du dv.
Since 5<=C<=8, the area is exactly [1+log(C/5)]/C, integrating first over s<=1/(yC) and then the remaining hyperbola. Therefore
  N(X)= c X log X + [2kappa-c log5-A]X+O(X^(3/4))
       = c X log X + [2kappa-integral (1+log C)/C]X+O(X^(3/4)).
This explicitly cancels the shared square overlap rather than treating two fixed-partner families as independent. The ordered and unordered counts differ by the usual diagonal correction: unordered count is (N+number of diagonal witnesses)/2, with diagonal O(sqrt X).

## 4. A sharp necessary fixed-partner bank size
The fixed-partner estimate gives the asymptotic witness density w_p for each physical p. Since H is odd, a bank covering all sufficiently large odd integers needs summed densities >=1/2. No bank of size <=47 meets this bound. To verify globally rather than scan an arbitrary interval, note
  w_p <= log(4/3)/(p+1)
by h_p>=p+1 and h_p<=l_p. For p>=89 this is <.003196467472, less than the 48th largest density among p=2..88. The optimal 48 partner addresses in decreasing density are
  2,3,4,5,6,7,8,9,11,10,13,12,15,14,17,16,19,18,21,23,20,22,25,27,24,26,31,29,28,30,35,33,39,32,34,37,38,36,43,41,47,45,42,40,46,44,51,49.
Certified interval sums: top47 < .498137818524743; top48 > .501405254640575. Proof is exact rational interval arithmetic: for h=h_p,l=l_p, log ratio = 2 sum_(j>=0) z^(2j+1)/(2j+1), z=h/(4l+3h)<=1/7. Ten terms, rounded down at scale 10^15, plus eleven units upper error suffice (tail <one unit). The sorted first48 are separated from any subsequent term by the integer intervals. This proves the threshold 48 on a necessary witness-count condition; collisions can only make coverage harder.

## Exact replay
For integer X=10^4,10^5,10^6,10^7, direct ordered counts are respectively
  7699, 114010, 1512386, 18843480.
Centered values (N-c X log X)/X: -.717928, -.719685, -.719357, -.719352. Approximate numerical kappa truncated at one million is -.13205628, consistent with d~-.719376. These approximations are not used in the proof.

```js
function Q(p){let B=2*p,ans=0;for(let j=0;2**j<=B;j++)if(!(B>>>j&1))ans+=Math.floor(B/2**(j+2))+(B>>>j+1&1);return ans}
const S=10n**15n;
function interval(h,l){h=BigInt(h);l=BigInt(l);let d=4n*l+3n*h,lo=0n;for(let j=0;j<10;j++){let k=2*j+1;lo+=2n*S*h**BigInt(k)/(h*BigInt(k)*d**BigInt(k))}return[lo,lo+11n]}
let A=[];for(let p=2;p<89;p++)A.push({p,v:interval(1+2*Q(p),1+2*p)});
A.sort((x,y)=>x.v[0]>y.v[0]?-1:1);
for(let j=0;j<48;j++)if(A[j].v[0]<=A[j+1].v[1])throw Error("order");
let lo48=A.slice(0,48).reduce((a,x)=>a+x.v[0],0n),hi47=A.slice(0,47).reduce((a,x)=>a+x.v[1],0n);
if(lo48<=S/2n||hi47>=S/2n||interval(1,1)[1]/90n+1n>=A[47].v[0])throw Error("density");
for(let X of [10000,100000,1000000,10000000]){
 let M=Math.floor(X/10),h=new Int32Array(M+1);
 for(let p=2;p<=M;p++)h[p]=1+2*Q(p);
 let cnt=0;for(let q=2;q*q*5<=X;q++)for(let p=q;p<=X/(5*q);p++)
  if(h[p]*h[q]+(2*p+1)*(2*q+1)-1<=X)cnt+=p===q?1:2;
 console.log(X,cnt);
}
```

## Archive dictionary and proof target
The [radical-inverse/Hammersley audit](https://github.com/eliottcassidy2000/math/blob/edaa2855d6f58d0aa70d04634511379bd6b4532c/05-knowledge/results/s91_f1_local_densities_20261110/audit/citations/check_radical_inverse.py) makes the dyadic cells actual arithmetic addresses. The [divisor-board Ferrers rank](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-zero-regiment-marked-residue-capacity-repair.md) motivates pricing one fixed component separately (the cited Collatz repair is an analogy of the marked-height constraint, not a divisor theorem). [Two-ray positive comparison](https://github.com/eliottcassidy2000/math/commit/792a090841a7b873f36677558de5208b26b558ac) gives the rational seam weights in the hyperbola. [One-apex modular compiler](https://github.com/eliottcassidy2000/math/commit/7ffa21afbd5a04fa562d8a490b3a49d3901de1ef) proves residue coverage despite individual fixed-family sparsity; together these distinctions identify the missing task as controlling collisions and gaps of the ACTUAL integer image. Allowing both shores generates enough witnesses on the X log X scale, unlike one partner. It does not yet certify even one missing Chan–Pak target or prove universal coverage.
