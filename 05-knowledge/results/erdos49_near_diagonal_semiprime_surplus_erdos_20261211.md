# Erdős #49: a power bound on the near-diagonal semiprime surplus

**PROVED for restricted strict totient chains; the [exact prime-maximal conjecture](https://conjectures.io/problems/erdos49-erdos-49-variants-primes-maximal) remains OPEN.** Fix \(0<\gamma<1/2\) and a fixed width constant \(D\ge1\). In addition to primes and perfect powers, allow distinct-prime products
\[
 n=pq,\qquad p<q,\qquad q-p\le D n^\gamma .
\]
Let \(T_\gamma(N)\) be the longest chain of these allowed integers up to \(N\) for which the totients are strictly increasing. Let \(E(N)\) count prime squares \(p^2\le N\) with no prime in \([p^2-p+1,p^2)\). Unconditionally, for every \(\epsilon>0\),
\[
 0\le T_\gamma(N)-\pi(N)-E(N)\ll_{\gamma,D,\epsilon}N^{\gamma+7/100+\epsilon},
 \qquad E(N)\ll_\epsilon N^{7/100+\epsilon}. \tag{1}
\]
Both conclusions persist after adding [Riemann's small-cofactor family](riemann_erdos49_small_cofactor_local_hall_capacity_20261211.md), including [the refined dyadic cutoff](erdos49_dyadic_hall_exact_phase_cutoff_20261211.md). The separation exponent \(1/4\) in the near-diagonal bank of [Hadamard](hadamard_erdos49_prime_anchor_gluing_semiprime_bank_20261211.md) gives an \(O_\epsilon(N^{8/25+\epsilon})\) bound for its extra surplus. Here the square-root-scale bins can contain several centers, and do not require the semiprimes themselves to form one strict chain. Separately, in an **unrestricted** prime-anchor path, the total positive contribution of edges between genuine prime anchors whose separation is at most \(C\sqrt x\) at left anchor \(x\), for fixed \(C\), is \(O_{C,\epsilon}(N^{57/100+\epsilon})\). This does not include more widely spaced anchors or the sentinel.

## 1. Count near-diagonal products in a square-root bin

If \(I=[u,u+\ell)\), \(u\asymp X\) and \(0<\ell\le\sqrt X/4\), the number of these products in \(I\) is \(O_{\gamma,D}(X^\gamma)\). Indeed, writing \(p=s-h,q=s+h\) (the even prime cannot occur at large \(X\) here), one has \(n=s^2-h^2\), \(h=O(X^\gamma)\), and \(s\asymp\sqrt X\). One may first split any square-root-scale bin into a bounded number of shorter bins to assume \(\ell\le0.1\sqrt u\) in the following estimate.

For \(s=\lceil\sqrt u\rceil\) the allowed \(h^2\) lie in an interval of length at most \(\ell\), giving \(O(1+\min(X^\gamma,X^{1/4}))\) choices. For \(s=\lceil\sqrt u\rceil+j\), \(j\ge1\), the lower endpoint of \(h^2\) is \(\gg j\sqrt X\), so the number of choices is \(O(1+X^{1/4}/\sqrt j)\). Moreover \(j\ll X^{2\gamma-1/2}\), by \(s^2-u\le O(X^{2\gamma}+\sqrt X)\) and the lower bound on \(h^2\) for \(j\ge1\). If \(\gamma<1/4\) there are eventually no such \(j\). Otherwise summing gives \(O(1+X^{2\gamma-1/2}+X^\gamma)=O(X^\gamma)\). This overcounts by allowing all integer \(s,h\); it needs no two-prime asymptotic. All implied constants for \(u\asymp X\) can instead be expressed using \(u\).

## 2. Charge each bin to its predecessor

Use half-step square-root bins \(b_i=\lfloor i^2/4\rfloor\) and \(B_i=[b_i,b_{i+1})\): their successive endpoints are \(s^2,s^2+s,(s+1)^2\). If a new semiprime \(n=pq\) is in \(B_i\), every prime in \(B_{i-1}\) is a blocker for \(n\). Indeed, its totient defect is at least \(2\sqrt n-1\). For \(n\in[s^2,s^2+s)\) the earliest predecessor is \(s^2-s\); for \(n\in[s^2+s,(s+1)^2)\) it is \(s^2\). In each case \(n-\min B_{i-1}<2\sqrt n-1\), for \(s\ge2\): the difference of the two sides increases in \(n\), and checking the last integer \(s^2+s-1\) or \(s^2+2s\) gives the inequality. This strict endpoint check matters. Each bin has its own predecessor so the same prime will not pay a second bin.

First make the [perfect-power reservations](weil_erdos49_prime_replacement_hall_perfect_power_reduction_20261211.md): reserve a blocker for every nonisolated prime square, and distinct blockers for all other sufficiently large perfect powers, in terminal intervals of length at most \(n^\theta\), where \(7/12<\theta<2/3\). These reservations remove only \(O(X^{\theta-1/2}\log X+\log X)\) primes from any \(B_{i-1}\) at scale \(X\). To see this, any reserved prime there belongs to a power within \(O(X^\theta)\) above the bin, since reserved primes for large powers exceed half the corresponding power. The count follows by summing the number of \(k\)-th powers in an interval of this length over \(k\ge2\): the spacing for each \(k\) is \(\gg X^{1-1/k}\).

Call a predecessor bin starting at \(b\) good if it contains at least \(c_0\sqrt b/\log b\) primes, where \(c_0>0\) is chosen sufficiently small. Its prime count still exceeds the reservations and the \(O_{\gamma,D}(X^\gamma)\) new demands. Assign distinct unused primes there to all new semiprimes in the following bin. A bad predecessor is allowed to pay nothing.

**Why these exact bins improve the exception exponent.** The interval \([b,b+\sqrt b]\) lies in the closure of the bin: for \(b=s^2\), its right endpoint is \(s^2+s\); for \(b=s^2+s\) its endpoint is below \((s+1)^2\). So badness implies \(\pi(b+\sqrt b)-\pi(b)\le c_0\sqrt b/\log b+1\). Apply [Järviniemi's prime-poor interval estimate, Theorem 3.2 with \(c=1/2\)](https://arxiv.org/html/2212.10965v2#S3). It bounds the number of disjoint intervals with this prime deficit and starts \(b\in[X,2X]\) by \(O_\epsilon(X^{7/100+\epsilon})\), with \(c_0\) chosen below its deficit constant. Within each of the two parity classes of bin indices the intervals are disjoint, so at most two applications are needed. This uses the deficit theorem rather than just an estimate on prime-free gaps.

For \(E(N)\), every empty blocker \([p^2-p+1,p^2)\) lies in an ambient gap from a prime \(r\le p^2-p\) to the next prime \(r^+>p^2\). Its length is at least \(p\ge\sqrt r\), so [Järviniemi's weighted long-gap bound, Theorem 1.1](https://arxiv.org/abs/2212.10965), after dyadic summation, bounds the total length of these ambient gaps up to \(2X\) by \(O_\epsilon(X^{57/100+\epsilon})\). The blocker intervals of different squares are disjoint even if some share an ambient gap, and each has length \(\gg\sqrt X\) at square scale \(X\). Dividing proves the \(E(N)\) bound after dyadic summation.

Each badly banked bin loses at most \(O_{\gamma,D}(X^\gamma)\) assignments. Summed across scales this gives \(O_{\gamma,D,\epsilon}(N^{\gamma+7/100+\epsilon})\) uncharged new semiprimes. Every charged composite in a chain removes its distinct assigned prime; the bounded initial segment is harmless. Conversely insert all isolated squares in the chain of primes: their blocker sets are empty and their totients are in order. This proves (1) for the first family.

## 3. Compatibility with the small-cofactor Hall margin

Add the small-cofactor family after these reservations and new assignments. At a large candidate \(n\asymp X\), [Riemann's proof](riemann_erdos49_small_cofactor_local_hall_capacity_20261211.md) gives a terminal blocker window of length \(H\asymp X\exp(-2\eta\sqrt{\log X})\). In that window the prime count exceeds the number of members of any selected strict small-cofactor chain by \(\gg H/\log^3 X\), before reservations, even if the refined dyadic cutoff is used (the original cutoff leaves \(\gg H/\log^2 X\)). The already-priced perfect-power reservations use \(O(\sqrt X\log X)\) of the margin.

Any new near-diagonal charge inside this window is assigned to a product lying in the window extended \(O(\sqrt X)\) on the right. Therefore at most
\[
 O_{\gamma,D}((1+H/\sqrt X)X^\gamma)
 =o(H/\log^3 X)
\]
new charges use the window, by the bin bound. The margin still pays each small-cofactor chain greedily: a prime previously assigned in the current window belongs to a previously processed composite also in that window, so it is already included in the local count of the selected chain. Discard overlaps between the allowed subfamilies when processing them; this can only improve availability. Thus the same absolute surplus bound holds in the larger family.

## 4. Total charge for square-root edges of unrestricted anchor paths

This sharpens the short-edge exceptional measure in [Kaczynski's square-root bank bound](kaczynski_erdos49_square_root_banks_exceptional_measure_20261211.md). For genuine anchors \(x<y\le x+C\sqrt x\), the totient rectangle holds \(O_C(\sqrt x/\log^2 x)\) composites by the two-prime upper sieve. Here is the input at the needed uniformity. Three prime factors counted with multiplicity force defect \(\ge n^{2/3}\), too large. Prime squares contribute \(O_C(1)\). All other fitting composites are \(pq\), with both factors in a fixed \(C\)-dependent multiplicative range around \(\sqrt x\), since \(p+q-1\le y-x\). Use the floor-sum estimate in the [grazing sieve](erdos49_totient_rectangle_grazing_sieve_20261211.md) on this larger fixed multiplicative range: for \(d_1,d_2\le x^{1/1000}\), products in the slab with \(d_1\mid p,d_2\mid q\) have main term \(A/(d_1d_2)\) with \(A=O_C(\sqrt x)\), and \(O_C(x^{1/3})\) error from the same second-derivative/floor estimates. The dimension-two Selberg sieve, with the same support, gives the claimed upper bound.

If an edge is positive it contains a qualifying composite \(n\). Then \(n-\varphi(n)\ge\sqrt n\) for any composite, and compatibility with the left anchor gives \(x\le\varphi(n)\). Thus \(y-x>\sqrt x\) and \([x,x+\sqrt x]\) is contained in its edge interval. Positivity also forces fewer intervening primes than qualifying composites, so the contained square-root interval has at most \(O_C(\sqrt x/\log^2 x)\) primes. This is below Järviniemi's deficit threshold. On one path these testing intervals are disjoint (the next anchor is no earlier than \(y\)); hence at scale \(X\) there are only \(O_{C,\epsilon}(X^{7/100+\epsilon})\) positive edges of this width. Each has gain at most \(O_C(\sqrt X/\log^2 X)\). Summing over scales proves the path bound; no limitation on chain entries in the remaining edges is used.

**Boundary.** The \(7/100\) comes from Järviniemi's bound on disjoint prime-poor intervals of exact square-root length. The half-step grid makes that input compatible with strict totient blocking. It is not a bound on the universal surplus \(f(N)-\pi(N)\). No nonempty surplus is exhibited, and the possible effect of individual exceptional bins is not resolved by this argument.

## Finite replay

With \(D=1\) and \(\gamma=1/3\), the half-step predecessor assignment through two million, after square reservations, checks 223 prime squares and pays all 2,204 distinct near-diagonal products across 1,545 nonempty demand bins. A separate strict LIS finds zero surplus in every prefix of this finite restricted family. As a control, using bins four times shorter in square-root coordinates leaves 15 products unpaid despite a zero LIS surplus. The replay checks the assignment, not the asymptotic frequency of bad bins.

~~~js
(function(){
const N=2000000,K=2;
const P=[],prime=new Uint8Array(N+1);prime.fill(1,2);
for(let p=2;p<=N;p++)if(prime[p]){
 P.push(p);if(p*p<=N)for(let z=p*p;z<=N;z+=p)prime[z]=0;
}
const pi=new Uint32Array(N+1),ph=new Uint32Array(N+1);
for(let n=1;n<=N;n++)pi[n]=pi[n-1]+prime[n];
let squares=0,bands=0,assigned=0,unpaid=0,empty=0,maxExcess=0,windows=0;
for(let i=0;i<P.length;i++){
 const p=P[i];if(p*p>N)break;
 ph[p*p]=p*(p-1);squares++;
 for(let j=i+1;j<P.length;j++){
  const q=P[j],n=p*q;if(n>N)break;
  if((q-p)**3>n)break;
  ph[n]=(p-1)*(q-1);bands++;
 }
}
const used=new Uint8Array(P.length),debt=new Uint8Array(N+1);
for(const p of P){
 const n=p*p;if(n>N)break;
 const u=pi[ph[n]],v=pi[n-1];
 if(u<v)used[u]=1;else {empty++;debt[n]=1;}
}
const b=i=>Math.floor(i*i/(K*K));
for(let i=1;b(i)<=N;i++){
 const l=b(i),r=b(i+1),a=b(i-1);
 if(l===r)continue;
 let u=pi[Math.max(0,a-1)],v=pi[Math.max(0,l-1)],demand=0;
 for(let n=Math.max(2,l);n<Math.min(r,N+1);n++)if(ph[n]&&Math.floor(Math.sqrt(n))**2!==n){
   demand++;
   while(u<v&&used[u])u++;
   if(u===v){unpaid++;debt[n]=1;continue;}
   if(!(ph[n]<P[u]&&P[u]<n))throw Error("outside blocker");
   used[u++]=1;assigned++;
 }
 if(demand)windows++;
}
if(bands!==assigned+unpaid)throw Error("missed carrier");
let cap=0;const tails=[];
for(let n=2;n<=N;n++){
 cap+=debt[n];
 if(prime[n]||ph[n]){
  const x=prime[n]?n-1:ph[n];let l=0,r=tails.length;
  while(l<r){const m=(l+r)>>1;if(tails[m]<x)l=m+1;else r=m;}
  tails[l]=x;
 }
 const e=tails.length-pi[n];if(e>cap)throw Error("prefix surplus");
 maxExcess=Math.max(maxExcess,e);
}
if([squares,bands,assigned,unpaid,empty,windows,maxExcess].join()!=="223,2204,2204,0,0,1545,0")throw Error("counts");
})();
~~~
