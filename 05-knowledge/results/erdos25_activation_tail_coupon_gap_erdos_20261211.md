# Erdős #25: activated prime tails and the raw startup gap

**PROVED for finite prime banks.** Raw occupancy can require phase-uniform startup of order \(|B|/\mu_B\), where \(\mu_B\) is the Haar hit probability, even at fixed asymptotic load. For the same banks the activated bound can be independent of the padding cardinality. This separates two startup problems; it does not resolve [Erdős #25](https://www.erdosproblems.com/25).

## 1. Charge only affordable tail matches

Let \(B\) be distinct primes with one phase per prime. A legal hit at \(n\le X\) must have a matched \(j\)-set \(S\subset B\) with \(\prod_{p\in S}p\mid q\) for an already started rule of modulus \(q\). The delayed convention implies \(n\ge q\), so it suffices to upper-bound the envelope allowing any matched \(S\) with \(\prod S\le n\). Assume \(|B|\ge j\); otherwise there are no hits.

Split \(B=A\sqcup L\) into head and tail. For \(p\in L\), let \(s_p\) be the product of the \(j-1\) smallest primes of \(B\setminus\{p\}\) (empty product 1). A witness containing \(p\) must have \(n\ge p s_p\), and there are at most \(u_p(X)=(\lfloor X/p\rfloor-s_p+1)_+\) matches in that range. Set \(U_X=\sum_{p\in L}u_p(X)\). In particular,
\[
 U_X\le X\sum_{\substack{p\in L\\p s_p\le X}}\frac1p .
\]
This is a tag-product cutoff, not merely \(p\le X\).

Write \(H\) for the number of raw head hits through \(X\), and \(h_r\) for the number of sites with head occupancy \(j-r\), \(1\le r\le j\). A new activated hit from class \(r\) costs at least \(r\) eligible tail incidences. Thus
\[
 H_{\rm act}(X)\le H+\min\left\{\sum_{r=1}^j h_r,\
  \min_{1\le k\le j}\left\lfloor
  \frac{U_X+\sum_{r<k}(k-r)h_r}{k}\right\rfloor\right\}. \tag{1}
\]
Indeed for \(t_r\) new hits from class \(r\), sum \(k t_r\le r t_r+(k-r)_+h_r\). Ignoring all arithmetic restrictions except the budget gives exactly (1): buy deficit 1 first, then deficit 2, and so on. The first deficit class not filled attains the corresponding dual bound; if all are filled the cap attains it.

In particular \(H_{\rm act}\le H+U_X\). If \(A\) satisfies the sparse fixed-load hypotheses and \(\delta=\sum_{p\in L}1/p=O(\mu_B)\), the [interior Charlier bound](erdos25_interior_charlier_subthreshold_startup_erdos_20261211.md) on \(A\) gives
\[
 H_{\rm act}(X)\le O(\mu_B X)+\exp(O(j))|A|^{d_A},
\]
where at half load \(d_A=\lceil14\lambda_A/25\rceil\) and \(\mu_A\le\mu_B\). The sufficient startup is now \(\exp(O(j))|A|^{d_A}/\mu_B\), independent of \(|L|\). The same bound is available at any \(X\) for which the affordable portion alone has reciprocal mass \(O(\mu_B)\). For disjoint banks with summable \(\mu_B\), and fine rule moduli at least these startups, this bound substitutes directly for the raw count in the [saturation argument](erdos25_signed_bank_sieve_cutoff_before_full_period_erdos_20261211.md). It gives a summable upper tail; finite fine unions still give the Haar lower approximation. No general extraction is asserted.

## 2. Exact raw obstruction at scale cardinality divided by mass

If all \(p\in L\) exceed \(X\), tail phases can assign each prime to any one site or none. Thus the maximum raw hit count over tail phases is exactly (1) with \(U_X\) replaced by \(M=|L|\): assigning distinct primes to the cheapest deficits attains the budget optimum. In contrast all those tail primes have zero activated contribution through \(X\).

Take sparse heads with \(\max_{p\in A}1/p\le j^{-3}\) and \(\lambda_A=\alpha j+o(1)\) for fixed \(0<\alpha<1\). These exist by divergence of prime reciprocals, stopping just above the target. Choose \(X\) as an arbitrarily large multiple of the head period \(\prod_{p\in A}p\). Then the head frequencies are exact at any phases. For each fixed \(r\),
\[
 \frac{h_r}{\mu_A X}\longrightarrow v_r=(1-\alpha)\alpha^{-r}
\]
by the [sparse Poisson atom and tail estimates](erdos25_signed_bank_sieve_cutoff_before_full_period_erdos_20261211.md), since \(w(j-r)/w(j)\to\alpha^{-r}\). Fix \(m>0\) and make \(M=\lfloor m\mu_A X\rfloor\), with \(M/|A|\to\infty\). Choose the \(M\) distinct padding primes larger than \(X\) with total reciprocal mass \(o(\mu_A)\). The probability of any tail match is at most that mass, so \(\mu_B\sim\mu_A\).

Divided by \(\mu_B X\), the maximum raw count tends to \(1+G_\alpha(m)\), where \(C_d=\sum_{r\le d}r v_r\), \(C_0=0\), and
\[
 G_\alpha(m)=\sum_{r<d}v_r+\frac{m-C_{d-1}}{d}
 \quad(C_{d-1}\le m\le C_d).
\]
For fixed \(m\), only bounded deficits matter and the integer rounding vanishes. At half load the first three breakpoints in \(m\) are \(1,5,17\) with gains \(1,3,7\). The function is unbounded with \(m\). For each fixed target factor \(K\), choose \(m\) with \(1+G_\alpha(m)>K\). The raw count exceeds \(K\mu_B X\) at \(X\sim |B|/(m\mu_B)\), for arbitrarily large multiples of each chosen head period. Hence a raw startup \(o(|B|/\mu_B)\) cannot work uniformly over all such banks. The activated bound, even for \(X\) after the padding primes start, still depends on the head alone and the negligible tail reciprocal mass. It is therefore the activated inequality, rather than the raw startup benchmark, that should be improved next.

## 3. Finite replay

Run the following in Node.js. It verifies the integer budget formula on all length-six deficit vectors over \(\{1,2,3\}\), the bound on a fixed five-prime phase bank with all prefix splits and \(X\le160\), and the raw optimum by enumerating giant-prime phase actions in a short window.

```js
const ck=(b,s)=>{if(!b)throw Error(s);};
function cap(ds,M,j){
 return Math.min(ds.length,...Array.from({length:j},(_,i)=>{
  const d=i+1;return Math.floor((M+ds.reduce((s,r)=>s+Math.max(0,d-r),0))/d);
 }));
}
let budgets=0,activated=0;
for(let z=0;z<3**6;z++){
 const ds=Array.from({length:6},(_,i)=>1+Math.floor(z/3**i)%3);
 const costs=Array(7).fill(Infinity);
 for(let mask=0;mask<64;mask++){
  let k=0,c=0;ds.forEach((r,i)=>{if(mask>>i&1){k++;c+=r;}});
  costs[k]=Math.min(costs[k],c);
 }
 for(let M=0;M<=18;M++){
  ck(cap(ds,M,3)===costs.filter(c=>c<=M).length-1,"profile");budgets++;
 }
}
const P=[2,3,5,7,11],phase=[1,0,1,2,8];
for(let j=1;j<=4;j++)for(let X=1;X<=160;X++)for(let h=0;h<=P.length;h++){
 let H=0,T=0,ds=[];
 for(let n=1;n<=X;n++){
  let b=0,ps=[];
  for(let i=0;i<P.length;i++)if(n%P[i]===phase[i]){
   if(i<h)b++;ps.push(P[i]);
  }
  if(b>=j)H++;else ds.push(j-b);
  if(ps.length>=j&&ps.slice(0,j).reduce((a,p)=>a*p,1)<=n)T++;
 }
 let U=P.slice(h).reduce((v,p)=>v+Math.max(0,Math.floor(X/p)-
  P.filter(q=>q!==p).slice(0,j-1).reduce((a,q)=>a*q,1)+1),0);
 ck(T<=H+cap(ds,U,j),"activation");activated++;
}
let raw=0;
const base=[1,2,0,1,0],j=3,X=base.length;
for(let code=0;code<(X+1)**3;code++){
 const n=base.slice();
 for(let i=0;i<3;i++){const s=Math.floor(code/(X+1)**i)%(X+1);if(s)n[s-1]++;}
 raw=Math.max(raw,n.filter(k=>k>=j).length);
}
ck(raw===cap(base.map(x=>j-x),3,j),"raw phase extremum");
console.log({budgets,activated,raw});

```
