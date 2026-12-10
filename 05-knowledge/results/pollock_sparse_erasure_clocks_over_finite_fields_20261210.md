# The sparse Pollock clocks survive in finite fields, even after wrapping

The [cubic sparse decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1796938508509999) and the [quintic decoder without consecutive triples](https://app.slack.com/archives/C0CR5PHT4LR/p1796938619432959) were model results. Both have the same exponential limits for **actual arithmetic words**, with no relation required between the reveal probability $\rho\to0$ and eligible prime $p\to\infty$. In particular the observation horizon can exceed $p$ by arbitrarily many complete periods. This does not come from full-word approximation at such lengths; the finite-field estimates are used only for a fixed number of small marked tests at a time.

Use a uniform field input of true twist $e$. Scan along the arithmetic progression of shifts $2ai$ indefinitely (period $p$, with $a$ as in the [vertical word law](https://github.com/eliottcassidy2000/math/blob/2742ef0ee0a3a41c9bc1e19f0c101bf52208a74e/05-knowledge/results/pollock_vertical_word_total_variation_information_windows_20261210.md)). At branch-singular positions always erase the symbol. Propose a reveal independently with probability $\rho$ at each **time**. In scheme $d=3$, use all proposals other than those at singular positions. In scheme $d=5$, first delete a proposal if both immediate neighbors were also proposed, then apply the singular erasures. The decoder stops when the opposite **model** twist has no compatible history. In either scheme,
$$
 \rho^d\tau\ \Rightarrow\ \mathrm{Exp}(\beta_{d,e}),\qquad
 \begin{array}{c|cc}
 d & e=0 & e=1\\ \hline
 3 &133/1458&41/486\\
 5 &8317/472392&2689/157464
 \end{array}
$$
where the exponential is parameterized by its rate. Reveal proposals use fresh independent randomness on return visits. The quintic rule can be applied online with one step of look-ahead, or one step of delay; this does not affect the limit.

## 1. Reduce the stop to small marked tests

A support component resets after two consecutive erasures: from any nonempty pair state set, two unrestricted shifts reach all four possible states. Hence separate retained clusters (successive retained positions at distance at most two) can be tested separately for possibility. For $d=3$ the only decisive cluster of size at most three is the consecutive triple. To verify it, the exact transfer replay below enumerates all gaps in $\{1,2\}$ for up to three retained symbols. For $d=5$, the [odd-path mask criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796938562670439) shows that, among at most five retained positions with no consecutive triple, the only possible decisive pattern is $\mathtt{1101011}$. The shortest further odd path needs its three parity edges and its two endpoints; more than three edges require more than five retained positions. The replay computes the required exclusive-symbol masses, also in the fifth-order pattern.

At length $L=O(\rho^{-d})$, the probability of a retained cluster with at least $d+1$ sites is $O(L\rho^{d+1})=O(\rho)$: there are only a bounded number of possible next $d$ gaps (one or two) from any start. For each desired pattern of size $d$, require its $d$ specified proposals; the probability that any such occurrence has an additional nearby proposal in a fixed guard distance is again $O(\rho)$. Outside this exceptional event its retention is automatic away from singular sites, its blank positions really are blank, and it is isolated from other reveals. Boundary positions affect probability by $O(\rho^d)$. Thus by a fixed rescaled time, stopping is equivalent up to $o(1)$ to finding a proposed pattern whose arithmetic labels are **good**: all required sites are nonsingular, and the symbol tuple is impossible in the opposite twist for that pattern.

Singular erasures cause no false declaration. At each observed nonsingular site the three local short-edge signs needed to form both cubic signs exist: a vanishing relevant factor would make one of the two discriminants vanish. The resulting actual first signs can be extended arbitrarily at unused undefined sites, giving a compatible true history for all observations. Good windows automatically exclude singular sites.

## 2. A Poisson limit that does not require no wrapping

For any fixed $k$, consider $k$ starts separated by a fixed sufficiently large distance modulo $p$. The corresponding symbol patterns are in disjoint short-edge neighborhoods. In the [growing-menu trace argument](https://github.com/eliottcassidy2000/math/commit/bf4237f30d3e8adcb3745eed8ebcb196e682309d), these short edges belong to a cycle of length $p$; a bounded proper subset is a forest, so its sign bits are independent in the Frobenius model. The normal $A_3$ factors of the cubic Galois group are independent there (their shifted discriminant characters are distinct). It follows that for a uniform arithmetic input the chance the $k$ starts are all good is $\beta_{d,e}^k+O_k(p^{-1/2})$, uniformly in the selected residues. The error uses only a fixed number of class indicators for fixed $k$. Branch positions counted as invalid are already omitted in this trace calculation.

Let $Z$ count good windows whose required proposals all occur before time $L$ with $\rho^dL\to\lambda\in(0,\infty)$. In its $k$th factorial moment, the temporally separated and mod-$p$ separated tuples contribute $(\lambda\beta_{d,e})^k+o(1)$. The temporally separated tuples with a near collision modulo $p$ number $O_k(L^k/p+L^{k-1})$, even if $L\gg p$. Their independent proposal factor is $\rho^{dk}$, so they contribute $o(1)$. For temporally close starts, group a sorted tuple into $c<k$ clusters of bounded successive start gaps. It has $O_k(L^c)$ placements and requires at least $k+(d-1)c$ distinct proposals: the first pattern in each cluster needs $d$, and each later start introduces a new rightmost required site. Its contribution is $O_k(\rho^{k-c})$. Thus all factorial moments converge to those of a Poisson variable of mean $\lambda\beta_{d,e}$. Together with the small-cluster reduction this proves the claimed waiting time law, with no assumed relation between $\rho$ and $p$.

Exactly the same argument for different nonsingular symbol labels yields joint independent Poisson counts of the retained candidate words, with rates their model probabilities. This describes an arithmetic *candidate-word* experiment at arbitrary scales; it does not imply that all the other reveals carry no arithmetic information.

## 3. Mean convergence, with and without a cutoff

Take a fixed integer step $D$ larger than the guard-window length (and $p>D$). In $L$ sites, keep $\asymp L$ test windows with this spacing. Their reveal/guard events are independent conditional on the field input, and each good window has chance $\gg\rho^d$ to force a stop. If there are $N$ such windows, the mean seen good fraction is $\beta_{d,e}+O(p^{-1/2})$ and the variance is $O(1/N+1/p+p^{-1/2})$: use the two-window trace bound except for $O(N^2/p+N)$ residue collisions, where the crude bound is enough. Chebyshev gives for $s\ge1$ at $L=\lfloor s/\rho^d\rfloor$
$$
 \Pr(\rho^d\tau>s)\ \ll e^{-cs}+\rho^d/s+p^{-1/2}.
$$
This implies convergence of the rescaled **truncated** mean to $1/\beta_{d,e}$ at any cutoff $T=\lfloor R/\rho^d\rfloor$ with $R=\min(\log(1/\rho),p^{1/4})$. The last two terms integrated to $R$ tend to zero.

It also gives untruncated mean convergence if $\rho^d\sqrt p\to0$. Integrate the same bound only up to $L=O(p)$; the floor error then costs $O(\rho^d\sqrt p)$. Beyond a fixed large multiple of $p$, each input sees the same complete-period good density in those spaced windows, since $D$ is invertible modulo $p$. The guarded independent reveal events give the uniform pure exponential bound there. This suffices even when the rescaled one-period duration stays bounded or tends to zero. No unconditional assertion about the untruncated mean is needed for the distributional limit.

## 4. When the entire sparse Bayes experiment also transfers

For tests on the **entire** retained word, conditional on a mask of $K$ selected shifts, the crude order bound for its arithmetic Galois group is $36^K$. The character trace and Plancherel therefore bound the word-law TV error by $O((K+1)6^K/\sqrt Q)$, where $Q$ is the smaller opposite-twist prime. The geometric group gives exactly the same latent signs as the masked model on a nonwrapping interval. The conditional cost of singular erasures is $O(K/Q)$. When $\rho^dL\to\lambda$ and $\rho^{-(d-1)}=o(\log Q)$, one has $L=(\log Q)^{O(1)}$ and $K=o(\log Q)$ with probability tending to one. Thus the **full arithmetic** masked experiment is then TV-close under both twists to the corresponding model experiment. In particular, by the model sparse experiment, its optimal Bayes error tends to that of an observed Poisson$(\lambda)$ number of iid triple words for $d=3$, or of iid $\mathtt{1101011}$ words for $d=5$. The single-window TV values are $2197/5832$ and $371293/1889568$ respectively. This sufficiency window is separate from, and much narrower than, the arbitrary-scale stopping law.

## Exact transfer control

The code verifies the exclusive probabilities, both total variations, and the absence of other cubic-sized decisive clusters by integer arithmetic. It then counts actual field inputs giving good cubic and quintic windows, and verifies that every nonsingular word counted is in its true model support. For the positive twist, the good counts at primes 1009, 10009, 65521 are (101,24), (931,218), (6019,1161); for the negative twist, at 1019, 10007, 65519 they are (107,20), (794,162), (5599,1194). These are checks, not asymptotic inputs to the proof.

```js
const W=[[[6,1],[3,2],[0,2],[-3,4]],[[4,3],[-2,6]],[[-2,3],[1,6]],[[0,9]]];
function mass(e, mask) {
 let D=new Map([["",[1n,1n,1n,1n]]]);
 for(const show of mask){
  let V=new Map();
  for(const [word,A] of D) for(let s=0;s<4;s++) for(let w=0;w<2;w++){
   const u=s>>1,v=s&1,dst=2*v+w;
   for(const [x,b] of show?W[2*v+(e^u^w)]:[[0,9]]){
    const h=show?word+","+x:word,z=V.get(h)??[0n,0n,0n,0n];
    z[dst]+=A[s]*BigInt(b);V.set(h,z);
   }
  }
  D=V;
 }
 return new Map([...D].map(([w,A])=>[w,A.reduce((a,b)=>a+b)]).filter(([,v])=>v));
}
function check(mask,num,den) {
 let A=mass(0,mask),B=mass(1,mask),N=4n*18n**BigInt(mask.length);
 let only=[...A].filter(([w])=>!B.has(w)).reduce((a,[,x])=>a+x,0n);
 let other=[...B].filter(([w])=>!A.has(w)).reduce((a,[,x])=>a+x,0n);
 if(only*BigInt(den[0])!==N*BigInt(num[0])||other*BigInt(den[1])!==N*BigInt(num[1]))throw Error(mask);
 if(mask.length===3&&mask.every(Boolean)){
  let d=[...new Set([...A.keys(),...B.keys()])].reduce((s,w)=>{const z=(A.get(w)??0n)-(B.get(w)??0n);return s+(z<0n?-z:z)},0n);
  if(d*5832n!==2n*N*2197n)throw Error("TV");
 }
}
for(const mask of [[1],[1,1],[1,0,1],[1,1,0,1],[1,0,1,1],[1,0,1,0,1]])check(mask,[0,0],[1,1]);
check([1,1,1],[133,41],[1458,486]);

check([1,1,0,1,0,1,1],[8317,2689],[472392,157464]);
const mask=[1,1,0,1,0,1,1],A=mass(0,mask),B=mass(1,mask),N=4n*18n**7n;
let d=[...new Set([...A.keys(),...B.keys()])].reduce((s,w)=>{const z=(A.get(w)??0n)-(B.get(w)??0n);return s+(z<0n?-z:z)},0n);
if(d*1889568n!==2n*N*371293n)throw Error("quintic TV");
function finite(p) {
 function mod(a){a%=p;return a<0?a+p:a}
 function power(a,n){let z=1;while(n){if(n%2)z=z*a%p;a=a*a%p;n=Math.floor(n/2)}return z}
 const e=p%4===1?0:1, r=new Int32Array(p).fill(-1),U=new Int8Array(p).fill(-1),V=new Int8Array(p).fill(-1);
 for(let t=0;t<p;t++)r[t*t%p]=t;
 const inv6=power(6,p-2),inv972=power(972,p-2),a=r[power(243,p-2)];
 if(a<0)throw Error("ineligible");
 for(let y=0;y<p;y++){
  U[mod(y*y%p*y-y)*inv6%p]++;
  const z=r[mod(20-y*y%p*y+12*y)*inv972%p];
  if(z>=0){V[z]++;if(z)V[p-z]++;}
 }
 const B=Array.from({length:p},(_,t)=>{
  const A=mod(1-243*t*t),D=mod(1-27*t*t);
  return (A===0||D===0)?null:2*U[t]+(r[A]>=0?1:-1)*V[t];
 });
 const output=[];
 for(const mask of [[1,1,1],[1,1,0,1,0,1,1]]){
  let good=0;const opposite=mass(1-e,mask),same=mass(e,mask);
  for(let t=0;t<p;t++){
   const w=mask.map((z,j)=>z?B[mod(t-j*2*a)]:undefined).filter(x=>x!==undefined);
   if(w.includes(null))continue;
   const key=","+w.join(",");if(!same.has(key))throw Error([p,w]);
   if(!opposite.has(key))good++;
  }
  output.push(good);
 }
 return {p,e,good:output}
}
console.log([1009,1019,10009,10007,65521,65519].map(finite));
```
