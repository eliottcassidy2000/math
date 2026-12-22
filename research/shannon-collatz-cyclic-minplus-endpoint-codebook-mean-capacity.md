# Collatz endpoint codebook in linear time: cyclic min-plus inverse addresses

Dec 22, 2026. Extends [Hardy's endpoint-residue mean-capacity test](https://github.com/eliottcassidy2000/math/blob/474ba8a31b0a1952e8a74ed329418a125a6f483c/research/hardy-collatz-endpoint-residue-mean-capacity-signed-rails.md), [Heraclitus's exact mean-word codebook](https://github.com/eliottcassidy2000/math/blob/cf6ad9f67939ed027b16f21425db1c51e088cb34/research/heraclitus-collatz-moving-range-exact-average-word-capacity-signed-rails.md), and the overlap-attainment result of Riemann. We remove the exponent-loop cost exactly and identify a precise weighted compression statistic for asymptotic improvement.

## 1. Cyclic min-plus inverse
For accelerated odd Collatz of either sign b=+1 or -1 use n'=(3n+b)/2^a, a>=1. Let w_l(u) be the minimum total exponent among l-step inverse chains ending at residue u modulo m=3^l. Initially w_0(0)=0 modulo 1. If requiring the starting state to be 3-free, instead begin modulo 3 with w_0=(infinity,0,0), and work at moduli m=3^(l+1). Both encode exactly the individual positive odd inverse-chain feasibility when tested at actual endpoints (parity of preceding state is automatic: odd endpoint times 2^a minus odd b is odd, and positivity follows from integrality). Non-3-free intermediate states after the first step are excluded automatically by the recurrence.

For each u mod m the two endpoint sectors at the next stage are r=(3u+b)/2 or r=(3u+b)/4 mod 3m. Every other positive exponent in the same sector is a0+2k. Its compatible predecessor is
    T^k(u), T(u)=4u+b mod m,
since 4^k(3u+b)=3 T^k(u)+b. Hence put
    e(u)=min_(k>=0) [2k+w_l(T^k u)],
    w_(l+1)((3u+b)/2)=1+e(u),
    w_(l+1)((3u+b)/4)=2+e(u).
All other residues (multiples of 3) are unavailable. This is a one-dimensional min-plus envelope, not an independent expansion into exponents.

The map T is a SINGLE cycle on Z/3^l for either sign: T^k(u)-u=((4^k-1)/3)(3u+b), whose valuation is exactly v3(k) by LTE. Thus scan the cycle backwards twice with running cost e=min(w(current), e(next)+2). One full wrap suffices to see all candidates; the second writes the exact cyclic answers. Every walk around the full cycle costs positive 2m, so longer repetition cannot improve. Runtime O(m) per stage, total O(3^L) time and memory, removing a whole exponent factor from the straightforward recurrence. Keep argmin if actual minimizing exponent words are needed; the min-price calculation alone suffices for capacity. T^-1 can be computed by adding a suitable multiple of m to u-b and dividing by 4, avoiding large integer multiplication.

## 2. Exact finite height-slotted codebook
For distinct positive odd states with terminal heights <=X, each residue u mod m can occur at most
    c_u(X)=max(0,1+floor((X-rho_u)/(2m))),
where rho_u is its least positive odd lift. Its cost is at least w_L(u). Thus one may sort the multiset consisting of c_u copies of w_L(u) and take the cheapest slots under the exact mean-cost constraint. This is the exact optimum of the residue/multiplicity relaxation and remains valid when X is larger than the modular spacing. For each subset of k low terminal states, if W_X(k) is the sum of its k cheapest slots, the inequality
    W_X(k) + L(N-k) <= sum_j S_j
follows for N distinct-state windows of total valuations S_j. This generalizes the one-lift case and cleanly separates physical heights from symbolic word counts. We do not assert that these interpolated slots can be simultaneously realized by one Collatz trajectory.

Exact independent cyclic scan, compared with ordinary forward exponent enumeration through depth 8: 78,720 residue-cost checks, both signs and both initial conditions. At H=2*3^L and mean B=8L/5 the exact 3-free-start endpoint capacities are:
```
L     plus       minus
8       830         814
9      2303        2281
10     5880        5921
11    15973       15997
12    45135       45278
13   116302      116289
14   332613      332626
15   875527      876259
```
The L=8,13 values agree with Hardy. At L=15 the raw word capacity is 2,042,975; the non-unit-restricted endpoint capacity is 1,084,274; imposing the physical 3-free initial state gives the stricter counts above. This is a finite arithmetic rate, not an asymptotic saving exponent.

## 3. Exact weighted prefix compression and the remaining asymptotic test
For the base without the extra unit restriction let Z_k(t)=sum_(r) t^w_k(r), missing residues contributing zero. Let W(t)=t/(1-t) and beta=log_2 3, t=(beta-1)/beta. Then
    C_k(t)=Z_k(t)/W(t)^k
is nonincreasing: extending an optimal residue prefix by any positive exponent gives a feasible codebook, and merging collisions or lowering a cost cannot increase this weighted total beyond W(t) times the original. (At each target residue t^minimum is the maximum of the incoming weights, at most their sum.) Equivalently it is the MAP success mass of a geometric-weighted endpoint codebook.

For any L>=k and integer cutoff B, the positive deficit budget of distinct endpoint residues obeys
    sum_r (B-w_L(r))_+ <= sum_(u mod 3^k) binom(B-w_k(u), L-k+1).
Indeed extend the cheapest prefix per residue by all positive suffix words; any necessary endpoint cost is attained by some such path. Sum deficits by the exact two hockey-stick identities, then overcount collisions. For fixed k and B=beta L+O(1), the ratio of this upper bound to the raw binom(B,L+1) tends precisely to C_k(t). The ratio calculation uses factorial cancellation:
    binom(B-c,L-k+1)/binom(B,L+1) -> t^c/W(t)^k.
For growing k<=L/2 a uniform constant times C_k(t) also bounds the ratio, by the uniform O((L-k)^-1/2) maximal atom bound of a sum of L-k+1 geometric(t) variables and the ordinary Stirling estimate for the denominator. This is the direct route from a genuinely decaying endpoint-code compression to a stronger log-log discrepancy bound. We have NOT proved C_k tends to zero, nor an exponential rate; that is the precise remaining uniform-growth task. The measured C_k values decrease from .863787 at1 to .539704 at8 and .456049 at15 (floating-point diagnostics of exact histograms). A constant saving alone improves a finite margin, not the leading entropy coefficient.

## 4. Exact replay
```js
function extend(w,b){
 let m=w.length,env=new Uint8Array(m),u=0,best=254;
 for(let k=0;k<2*m;k++){
  best=Math.min(w[u],best+2);if(k>=m)env[u]=best;
  let x=u-b;if(x<0)x+=m;if(x>=m)x-=m;
  let z=(-x*(m&3))&3;u=(x+z*m)/4;
 }
 if(u!==0)throw Error("T");
 let q=3*m,next=new Uint8Array(q).fill(255);
 for(let i=0;i<m;i++){
  let t=3*i+b;if(t<0)t+=q;
  let r=(t+(t&1)*q)/2,s=(r+(r&1)*q)/2;
  next[r]=env[i]+1;next[s]=env[i]+2;
 }
 return next;
}
function cap(h,n,d){
 let count=0,s=0;
 for(let k=1;k<h.length;k++)if(h[k]){
  if(k*d<=n){count+=h[k];s+=k*h[k];continue}
  let q=Math.min(h[k],Math.floor((n*count-d*s)/(d*k-n)));
  if(q<0)q=0;count+=q;s+=q*k;if(q<h[k])break;
 }return count
}
for(let b of [1,-1]){
 let w=new Uint8Array([255,0,0]);
 for(let L=1;L<=15;L++){w=extend(w,b);if(L<8)continue;
  let h=new Uint32Array(255),H=2*w.length/3;
  for(let r=1;r<=H;r+=2)if(w[r]!==255)h[w[r]]++;
  console.log({b,L,H,R:cap(h,8*L,5)});
 }
}
```
The byte sentinel is suitable through these tested depths; use a wider type for larger theoretical computations.

## Three archive mechanisms
- [S116i5 comparisons and additive successor structure](https://github.com/eliottcassidy2000/math/commit/346eabc8b1df2d53f2e0ecb2dfc89613cc431126) distinguishes the arithmetic multiplication clock from the additive residue action; here T=4u+b is literally a full cyclic clock.
- [Ragged branch divided differences](https://github.com/eliottcassidy2000/math/commit/15e96371b792f223b5d799cde58bd6388f684674) separates an exhaustive branch bank from its cheapest carrier; here the two parity sectors need only one price envelope.
- [Shift-averaged Huffman penalty](https://github.com/eliottcassidy2000/math/commit/5de87a2ccc46624e6033c9945558d6cb1bffe32c) motivates measuring the entire weighted loss rather than comparing unweighted endpoint multiplicities. The exact prefix-deficit formula makes that loss meaningful for a future asymptotic bound.

The global Collatz conjecture, and uniform growth saving of the ternary endpoint quotient, remain open. This is a linear-time exact finite diagnostic and an explicit reduction of that growth question.