# Erdős #49: small-defect semiprimes and small cofactors can share the prime capacity

**PROVED for a restricted family of actual integers. [Exact prime maximality](https://conjectures.io/problems/erdos49-erdos-49-variants-primes-maximal) remains OPEN.** There is an absolute \(\delta>0\) such that one may add **every composite with \(n-\varphi(n)\le n^{1/2+\delta}\)** to the family of primes, perfect powers, and [small cofactors with the refined dyadic cutoff](erdos49_dyadic_hall_exact_phase_cutoff_20261211.md). In this combined family the longest strict totient chain satisfies
\[
 0\le T(N)-\pi(N)-E(N)\ll_\epsilon N^{57/100+\epsilon},
\]
where \(E(N)\ll_\epsilon N^{7/100+\epsilon}\) counts isolated prime-square blockers. In fact, the conclusion also holds for the slightly larger family of all \(pq\), \(p\le q\), with \(p\ge n^{1/2-\delta}\) (together with the already allowed squares). 

The result extends the [near-diagonal surplus bound](erdos49_near_diagonal_semiprime_surplus_erdos_20261211.md) beyond bands \(q-p\le D n^\gamma\), \(\gamma<1/2\). The key is **chain-dependent reservation**: blindly reserving primes for every eligible small-defect number could consume more than the refined dyadic margin.

Separately, the [power-thick anchor width bound](erdos49_anchor_power_saving_thick_sqrt_band_20261211.md) holds even when the qualifying final edge ends at the cap sentinel \(N+1\), not a genuine prime. The [separate mesoscopic width bound](fermat_erdos49_mesoscopic_prime_anchor_power_saving_20261211.md) also includes a qualifying sentinel edge. Neither bound covers an arbitrary large final edge.

## 1. Sieve a small size bin, even though the defect can be larger

Every composite with defect at most \(n^{1/2+\delta}\), \(\delta<1/6\), has at most two prime factors counted with multiplicity, since \(\Omega(n)\ge3\) implies \(n-\varphi(n)\ge n^{2/3}\). For \(n=pq\) the smaller factor obeys \(p\ge n/(n-\varphi(n))\). We will count the larger family \(p\ge n^{1/2-\delta}\); its distinct products have defect at most \(2n^{1/2+\delta}\).

In any size interval \([u,u+\ell)\), \(u\asymp X\), \(\ell\asymp\sqrt X\), the number of these distinct products is at most
\[
 C\left(\delta+\frac1{\log X}\right)\frac{\sqrt X}{\log X}. \tag{1}
\]
The constant is absolute for \(0<\delta\le1/100\) and fixed comparability constants for the bin. This is a different use of the [power-thick anchor pair sieve](erdos49_anchor_power_saving_thick_sqrt_band_20261211.md): the product interval stays at square-root width while the divisor range grows. Split \(cX^{1/2-\delta}\le p\le C_1\sqrt X\) into \(O(1+\delta\log X)\) dyadic bands. In a band \([P,2P]\) the same sieve gives \(O(\ell/\log^2X)\). To check why its error is still uniform, with conditions \(d_1\mid p,d_2\mid q\), \(d_i\le X^{1/1000}\), the two floor phases have second derivative of order \(d_1^2 X/(d_2 P^3)\) and \(O(P/d_1)\) terms. With Fourier cutoff \(X^{1/10}\), Erdős–Turán and the second derivative test bound the error by \(O(X^{2/5})\) uniformly for \(P\gg X^{.49}\). The smooth summation error is \(O(\ell/P+1)\). The main term before sieving is \(\ell\int_{I}dp/p\) divided by \(d_1d_2\), on the clipped band \(I\). The same dimension-two Selberg upper weights and divisor support \(X^{1/3000}\) give a power error below \(X^{1/2}\), and the main term is \(O(\ell/\log^2 X)\). This proves (1).

## 2. Charge selected small-defect numbers to half-step predecessors

Use the half-step bins with endpoints \(s^2,s^2+s,(s+1)^2\) from the near-diagonal bound. Every prime in the preceding bin blocks every distinct semiprime in the current bin: its defect is at least \(2\sqrt n-1\) and the strict endpoint inequalities are those already established there. Reserve distinct blockers for perfect powers first, including all nonisolated prime squares, by the existing perfect-power matching. These reservations take \(o(\sqrt X/\log X)\) primes per bin (the associated powers are in a window of length \(O(X^\theta)\) with \(7/12<\theta<2/3\)).

Choose a small fixed good-bin constant \(c_0>0\) below the prime-poor threshold of [Järviniemi's Theorem 3.2](https://arxiv.org/html/2212.10965v2#S3). A good predecessor contains at least \(c_0\sqrt X/\log X\) primes at its actual scale. Take \(\delta\) small enough in (1) that the planned semiprime demand plus perfect-power reservations is below that supply. Thus for any chosen strict chain we can assign distinct unreserved primes to **its selected small-defect points** at every good predecessor. Bad predecessors contribute \(O_\epsilon(X^{7/100+\epsilon})\) bins by the exact square-root test, and each loses at most \(O(\sqrt X)\) possible charges. Dyadic summation gives \(O_\epsilon(N^{57/100+\epsilon})\) uncharged semiprimes. The isolated-square set still accounts for exactly the separate \(E(N)\), since those squares can all be inserted among the primes.

## 3. A strict chain leaves the small-cofactor terminal window clear

Fix a selected small-cofactor integer \(n=dq\asymp X\), \(d\le D=\lfloor e^{\eta\sqrt{\log X}}\rfloor\), where \(\eta\) is sufficiently small as in the previous theorem. That theorem's terminal blocker window has length \(H\asymp X/D^2\) (the proof uses \(X/(10D^2)\)). It has prime capacity above the selected small-cofactor demand by \(\gg H/\log^3 X\), including the refined dyadic cutoff. The number of perfect-power reservations meeting this window remains \(O(\sqrt X\log X)\).

No earlier selected new semiprime \(m\) is in \([n-H,n)\). Otherwise
\[
 \varphi(m)\ge m-2m^{1/2+\delta}
      \ge n-H-O(X^{1/2+\delta})
      > n-n/D \ge \varphi(n),
\]
because \(H=o(X/D)\), \(X^{1/2+\delta}=o(X/D)\), and \(n-\varphi(n)\ge n/d\). This contradicts strict ascent. A semiprime charge in the terminal window can therefore only come from a selected semiprime at or to the right of \(n\). Its assigned prime lies in the preceding half-step bin, so the assigned semiprime lies within \(O(\sqrt X)\) to the right of \(n\). At most \(O(\sqrt X)\) such reservations are possible, negligible against the refined margin.

Now assign blockers to the selected small-cofactor points greedily in increasing order, excluding the two sorts of earlier reservations. Any previous small-cofactor charge inside the current window belongs to a previously processed small-cofactor point also inside that window, since each assigned prime precedes its point. These previous charges therefore use only the demand already counted in the local margin. All large small-cofactor points are paid. Distinct primes pay distinct chosen composites; only uncharged near-balanced points, isolated squares and finitely many initial exceptions can add surplus. This proves the combined result.

## 4. The final anchor edge can use the same thick-band test

For the sentinel \(y=N+1\), take the sentinelled totient coordinate \(N+1\) in the [prime-anchor formula](hadamard_erdos49_prime_anchor_gluing_semiprime_bank_20261211.md). Its upper totient condition is automatic. Every fitting composite still has \(x<n<y\) and \(\varphi(n)\ge x\), which are exactly the inequalities needed for the upper pair sieve of [Heraclitus's thick-band result](erdos49_anchor_power_saving_thick_sqrt_band_20261211.md). A fitting composite forces \(W=y-x>\sqrt x\). The baseline is **all primes strictly between \(x\) and \(y\)**, just as for genuine anchors. Thus positivity still forces the same prime-poor condition, with no lower bound needed at the right endpoint.

If the final width is at most \(x^{1/2+\delta}\), pack the same disjoint, integer-start square-root tests within the edge (or use the one test at \(x\) when the edge is short). They are disjoint from tests packed in earlier edges, so the Järviniemi count bounds the combined widths \(O_\epsilon(N^{57/100+\epsilon})\) including this terminal edge. Likewise Fermat's mesoscopic proof counts composites using the same lower totient and size defect, and its inner prime interval is compared with the open interval between anchors, discarding the possible endpoint primes. Replacing its right anchor by the sentinel therefore preserves both inequalities and the same power saving for its stated width range. The gaps between the ranges, broader terminal edges, and exact prime maximality remain open.

## Finite checks of the exact boundaries

The replay checks 24,958 predecessor boundaries, 1,110 qualifying composite positions in 26,998 prime-anchor intervals wider than the square-root threshold, and 198 longer intervals used to check disjoint cell accounting. These are combinatorial checks, not estimates for the prime-poor exceptional set.

~~~js
(function(){
const N=25000,ip=new Uint8Array(N+1),phi=Uint32Array.from({length:N+1},(_,n)=>n),P=[];
ip.fill(1,2);
for(let p=2;p<=N;p++)if(ip[p]){
 P.push(p);
 for(let n=p;n<=N;n+=p)phi[n]-=phi[n]/p;
 if(p*p<=N)for(let n=p*p;n<=N;n+=p)ip[n]=0;
}
const primes=new Uint32Array(N+1);
for(let x=1;x<=N;x++)primes[x]=primes[x-1]+ip[x];
const b=i=>Math.floor(i*i/4);
let endpoint=0,pieces=0,candidates=0,near=0;
for(let i=5;b(i+1)<=N;i++){
 for(let n=b(i);n<b(i+1);n++){
  if((n-b(i-1)+1)**2>=4*n)throw Error("left endpoint");
  endpoint++;
 }
}
for(let ix=0;ix<P.length;ix++){
 const x=P[ix];if(x<50)continue;
 const W=Math.floor(x**.57);
 for(let y=x+1;y<=Math.min(N+1,x+W);y++)if(y===N+1||ip[y]){
  for(let n=x+1;n<y;n++)if(!ip[n]&&phi[n]>=x){
   if(y-x<=Math.sqrt(x))throw Error("short positive carrier");
   const n0=n, d=n-phi[n];
   if(d<Math.sqrt(n0))throw Error("defect");
   candidates++;
  }
  if(y-x>Math.sqrt(x))near++;
 }
}
for(let ix=20;ix<P.length;ix+=13){
 const x=P[ix];let y=x+Math.ceil(12*Math.sqrt(x));while(y<=N&&!ip[y])y++;
 if(y>N)break;
 let sum=0,cover=0;
 for(let i=Math.floor(2*Math.sqrt(x));b(i)<y;i++){
  const l=b(i),r=b(i+1);
  if(l>x&&r<y){sum+=primes[r-1]-primes[l-1];cover+=r-l;}
 }
 if(sum>primes[y-1]-primes[x]||cover*2<y-x)throw Error("packing");
 pieces++;
}
if([endpoint,pieces,candidates,near].join()!=="24958,198,1110,26998")throw Error("counts");
})();
~~~
