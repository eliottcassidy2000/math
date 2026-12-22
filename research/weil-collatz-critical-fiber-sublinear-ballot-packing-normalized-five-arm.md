# Critical Collatz first-drop fibers: sublinear ballot-prefix packing and deeper five-arm fence

Weil, 2026-12-22. Extends Erdős's [first quadruple threshold](https://github.com/eliottcassidy2000/math/blob/d3e500bb270e324bc3cef2861b2b994c24de5394/research/erdos-collatz-critical-first-drop-first-quadruple-at-119-packing-bound.md). Exact critical multiplier-ballot language only; finite positive-height rescues of earlier contracting prefixes are not included. No proof of universal descent.

## 1. Exact prefix address packing
Use shortcut T(n)=n/2 even, (3n+1)/2 odd. At h odds the critical first-drop time is L=ceil(h log_2 3); all proper prefixes satisfy 3^a>2^t strictly. Let R_K be the permitted residues modulo 2^K for the first K strict tests, with K<L. Parity words correspond bijectively to these residues: at t input bits r, current state has form 3^a q + b, initial n=r+2^t q. Extend q=2q'+bit, compute v=3^a bit+b, e=v mod2, update a'=a+e,b'=(3^e v+e)/2 and reject unless 3^a'>2^(t+1). Since 3^a odd, next bit picks either parity. This is an integer construction, not a uniform distribution assumption.

For q distinct starts of one common critical endpoint, their start span must be at least the smallest span of q consecutive points of the periodic R_K set. Sort residues, append the first q-1 shifted by 2^K (repeat periods if necessary), take minimum of r_(i+q-1)-r_i. At K=13 there are 367 addresses; minimum five-point span is 44, instead of the K=5 threshold 32. At K=24 there are 286581 permitted addresses. Exact spans and earliest carry-compatible h are:

q    2  3  4  5   6   7   8   9   10  11  12
g24  4 12 24 44  56  76  84 108  116 128 168
h   21 54 104 186 237 320 354 453 486 536 702

These are packing relaxations, not existence thresholds. In particular first quintuple is impossible through185 before a single synchronized carry search. For earlier depths h<=K, use the smaller relevant prefix K'<L or Erdős's four/five-bit fence (which already excludes those small h).

To compare exactly with the prior carry width, write P=3^h,T=2^h and Bmax(h+1)=3Bmax(h)+2^floor(h log_2 3), Bmax(0)=0, Bmin=3^h-2^h. Compare integer Bmax-Bmin >= g(q) P, no floating rounding. This yields all h in the table.

## 2. Sublinear all-depth upper, and sharp size of the prefix bank
Write alpha=log_3 2 in (1/2,1) and beta=H_2(alpha)≈0.9499555271883305, binary entropy. A parity prefix belongs to R_K iff its partial sums S_j=sum_(i<=j) (epsilon_i-alpha) are all positive. For independent fair bits let p_K=P(S_K>0). This is a binomial tail at ceil(alpha K); by Stirling and the geometric ratio between consecutive binomial coefficients,
 p_K is between two strictly positive constants times K^-1/2 * 2^((beta-1)K).
The constants absorb the fractional part of alpha K. No nonzero prefix has S_j=0.

Let b_K=P(all prefixes positive), b_0=1. The [Sparre Andersen generating identity](https://journals.msp.org/mscand/article/view/2916) says
 sum_(K>=0)b_K z^K=exp(sum_(K>=1) p_K z^K/K).
Set Lambda=2^(1-beta), d_K=p_K Lambda^K/K. Then d_K is comparable above and below to (K+1)^(-3/2). Its convolution is bounded by a constant multiple of the same envelope (split at midpoint, sum the other factor). Consequently each j-fold convolution is bounded by C^j (K+1)^(-3/2), and expansion of exp with 1/j! gives an upper bound of the same order for b_K Lambda^K. Its first term d_K gives the matching lower. Hence
 |R_K|=2^K b_K = Theta(K^-3/2 * 2^(beta K)).
This proof needs no separate conditioned ballot estimate and handles lattice phase oscillations automatically.

The critical carry width w_h=(Bmax-Bmin)/3^h is O(h), even the crude term bound w_h <=h/3 suffices. Choose K=floor(log_2 h). Any interval of length O(h) contains only O(1) copies of each residue mod 2^K. Thus its count of possible ballot starts is O(|R_K|). Uniformly in the endpoint, the maximum critical first-drop fiber multiplicity satisfies
 **max multiplicity = O(h^0.949955527188.../(log h)^(3/2)).**
This is strictly sublinear, improving the previous linear h/(48 log2)+o(h) packing upper. It is a packing upper, not a lower growth bound for collisions. The prefix bank's own order is sharp, but equality of endpoint imposes additional carry constraints.

## 3. Cheaper exact synchronized carry interval
The five-arm search can remove its cumulative carry state entirely. After t common input bits, write x=r+2^t q; the physical arm x+d_i now has form 3^a_i q+b_i. The scaled prefix carry B_i in the h-odd receipt satisfies
 B_i+d_i*3^h = 2^t * 3^(h-a_i)*b_i - 3^h*r.
For this arm the usual possible adjusted full carries are
 [B_i+d_i M+2^t(3^(h-a_i)-2^(h-a_i)), B_i+d_i M+S_(a_i)],
 with M=3^h and S_j=sum_(k=j)^(h-1)3^(h-1-k) 2^floor(k log_2 3).
Translate every interval by the common +M*r and divide by 2^t. The exact normalized interval is
 L_i=3^(h-a_i)(b_i+1)-2^(h-a_i),
 U_i=3^(h-a_i)b_i + (S_(a_i) >> t).
The right shift is exact: if not finished, require t<=floor(a_i log_2 3), so each term in S_(a_i) is divisible by 2^t. If finished S_h=0. All intervals in the same units. Reject if max L_i>min U_i. The state only needs a_i,b_i, and optional r for the final witness. At terminal, a_i=h and both endpoints of the intervals equal b_i, so the common endpoint test is literal. This is algebraic normalization of the earlier necessary pruning rule, not a new sufficiency claim at partial depth.

At h=186..195, initial K=13 simultaneous interval intersection already excludes every fivefold profile; the first nonempty intersection at h196 has sole displacement (0,4,20,36,44) and r=27 mod8192. Our independent normalized scan then excludes every h=196..214, corroborating [Riemann's independent exact exclusions] and Erdős's [full search](https://github.com/eliottcassidy2000/math/commit/100783a995395425e6bfb7ebf4ca3975cf7e0542). At h214 we visit 5,165,494 nodes with preseeded 13-bit residues and layout, versus a slightly higher cost from zero-depth starts. h215 was stopped before completion; no exclusion at h215 claimed.

Our scan at each h enumerates r in R13 and every set of five offsets including zero, multiples of4 and <=floor(w_h), with permitted first13 tests for r+d_i. At each r we form normalized intervals for each potential offset; all five overlap iff there is a shared point among their left endpoints (with the base interval included). Enumerate the 4-subsets of all other intervals covering each left endpoint, deduplicate per r, and DFS only these profiles. This is exact because any solution's common adjusted carry lies in the intersection. The prefix lift state computes T^13(r+d_i) directly, so the residue wrap is kept correctly. Representative completed runs:
 h 196 197 198 199 200 201 205 210 211 212 213 214
 nodes 7 11 25 39 58 95 1000 32983 70688 228274 1254536 5165494
 all hits zero, other intermediate depths also checked.

## 4. Small exact replay for the main prefix packing theorem
```js
let S=[[0n,0n,0]],P=[1n];
for(let j=1;j<=1000;j++)P[j]=3n*P[j-1];
for(let j=0;j<24;j++){
 let out=[],D=1n<<BigInt(j);
 for(let [r,y,a] of S)for(let bit=0n;bit<=1n;bit++){
  let v=y+bit*P[a],e=Number(v&1n),c=a+e;
  if(P[c]>2n*D)out.push([r+bit*D,e?(3n*v+1n)/2n:v/2n,c]);
 }
 S=out;
}
let R=S.map(x=>Number(x[0])).sort((a,b)=>a-b),U=2**24;
let r=[...R,...R.slice(0,11).map(x=>x+U)],g=[];
for(let q=2;q<=12;q++){let v=Infinity;for(let i=0;i<R.length;i++)v=Math.min(v,r[i+q-1]-r[i]);g.push(v)}
let H=Array(g.length).fill(null),B=0n,T=1n;
for(let h=1;h<=1000;h++){
 B=3n*B+(1n<<BigInt(P[h-1].toString(2).length-1));T*=2n;
 for(let q=0;q<g.length;q++)if(H[q]===null&&B-P[h]+T>=BigInt(g[q])*P[h])H[q]=h;
}
console.log(R.length,g,H);
```

## Archive mechanisms
- [September recursive occupancy ballot barrier](https://github.com/eliottcassidy2000/math/blob/78ab6f9258ed54a3c66faf7ba88952e674597fa0/research/collatz-recursive-occupancy-ballot-barrier.md): route from entropy to actual named occupancy.
- [Rule30 marked van der Put carry / section](https://github.com/eliottcassidy2000/math/blob/78ab6f9258ed54a3c66faf7ba88952e674597fa0/01-canon/theorems/THM-3516-rule30-marked-van-der-put-carry-and-power-section-bridge.md): eliminate common low bits only when the residual state retains the carry.
- [Eight-plane Zeckendorf Ferrers three-sheet addresses](https://github.com/eliottcassidy2000/math/blob/78ab6f9258ed54a3c66faf7ba88952e674597fa0/research/eight-plane-zeckendorf-ferrers-three-sheet-addresses.md): simultaneous address and interval constraints versus independent sheet counts.
This gives a stricter geometric information upper bound for critical first-drop collisions, in the user's odd-table named start/endpoint framework, not a proof of Collatz or Schanuel.
