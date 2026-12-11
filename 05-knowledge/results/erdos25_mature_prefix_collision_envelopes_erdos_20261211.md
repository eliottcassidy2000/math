# Erdős #25: Mature prefix envelopes for unbounded residue collisions

**PROVED, restricted natural-density theorem.** The [occupied-group threshold](erdos25_residue_collision_occupancy_threshold_erdos_20261211.md) capped the number of groups any one \(p\)-adic value can satisfy. Here it may satisfy *all* groups, with no uniform cap on that multiplicity. Keep the first \(s\) distinct groups along each prime-power prefix and account for the rest through a common, positive envelope over all tail banks. Taking a supremum *before* pricing the envelope matters: the sum of the individual bank prices can diverge. The unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

## Statement

As in the threshold theorem, use finite banks \(j\) of residue rules \(C_m=[a_m]_m\) with globally distinct moduli, arbitrary finite activation \(T_m\ge m\), and \(n_j\ge1\) groups of allowed prime-power residue tests. A rule must carry a passing test of modulus \(p^a\mid m\) in at least \(\alpha n_j\) distinct groups. Fix constants \(s\in\mathbb N\) and \(0\le q<\beta<\alpha\le1\). Write \(\delta=\alpha-\beta\).

At a node \(v=[b]_{p^a}\) of the \(p\)-adic prefix tree, let \(R_{j,p}(v)\) be the number of distinct groups in bank \(j\) with a mark at \(v\) or an ancestor of \(v\). Depth zero has no marks. Let \(R_{j,p}(x_p)\) count the same groups along the whole branch. Keep a mark exactly when its group is among the first \(s\) distinct groups seen on its ancestor path, counting by earliest depth and breaking ties by any fixed group ordering. Assume the mean Haar occupancy of the groups **after** keeping only these marks is at most \(q\) in every bank. Assume also \(\sum_j e^{-c n_j}<\infty\), where \(c=c(q,\beta,s)>0\) is from the threshold theorem (for example, \(n_j\ge j\) suffices).

Define the tail loss envelope
\[
 F_{p,J}(v)=\sup_{j\ge J}\frac{(R_{j,p}(v)-s)_+}{n_j},\qquad
 F_{p,J}(x_p)=\sup_{j\ge J}\frac{(R_{j,p}(x_p)-s)_+}{n_j}.
\]
Use \(W_J(x)=\sum_p F_{p,J}(x_p)\) on \(\widehat{\mathbb Z}\), \(W_\infty=\lim_J W_J\), and assume \(\int W_{J_0}\,d\mu<\infty\) for some \(J_0\). Let \(V=\bigcup_m C_m\), \(H=\mu(V)\), and \(U=\bigcup_m \{u\ge T_m:u\in C_m\}\). Then
\[
 H\le\underline d(U)\le\overline d(U)
 \le H+\delta^{-1}\int_{\widehat{\mathbb Z}\setminus V}W_\infty\,d\mu . \tag{1}
\]
In particular \(d(U)=H\) if the normalized loss tends to zero almost everywhere at every prime, or more generally if \(W_\infty=0\) almost everywhere off \(V\). The corresponding logarithmic density also equals \(H\) in these cases.

## 1. Shallow tests win without splitting cylinders

Along a branch the first \(s\) groups, once seen, cannot be displaced by deeper arrivals. Among groups whose first mark is at the same node, their order is fixed, and all those marks are seen at once. Thus at every depth the number of groups with a kept test at or above the node is exactly \(\min(s,R_{j,p}(v))\). Each mark is kept or rejected **as a whole cylinder**. This produces the hard pointwise cap \(s\), simultaneously at every depth, and realizes the smallest possible deleted group count \((R_{j,p}(v)-s)_+\) at every prefix under that cap.

For each bank, call a rule good if it has a kept divisible witness in at least \(\beta n_j\) groups. Good rules satisfy the previous threshold theorem with \(\beta\) in place of \(\alpha\). Their activated union through \(X\) has at most \(CXe^{-cn_j}\) integers.

For another rule \(C_m\) that hits \(u\le X\), choose an original divisible witness in each group where it has one, prioritizing the *shallowest at its prime* if that prime is chosen. More than \(\delta n_j\) distinct witnessed groups have no kept divisible witness. Assign each such group to one of its witnessing primes \(p\). Write \(p^{a_p}\parallel m\) there. On the branch of \(u\), precisely \((R_{j,p}([u]_{p^{a_p}})-s)_+\) groups have an original but no kept mark through depth \(a_p\); the number assigned to \(p\) is at most this. Since \(p^{a_p}\le m\le X\), for tail bank \(j\ge J\) we have
\[
 \delta<\sum_{p\mid m}F_{p,J}([u]_{p^{a_p}}).
 \tag{2}
\]
Detecting an overlap by adding a new deep test after the rule had already matured would not justify (2). Choosing the shallow prefixes first avoids that error.

## 2. A least positive envelope with the right activation time

The maximum across banks is monotone down each branch, even when different banks attain it at different depths. Let
\[
 \lambda_{p,J}(v)=F_{p,J}(v)-F_{p,J}(\operatorname{parent}v)\ge0
\]
at positive depths, and \(d(v)=p^a\) for a depth-\(a\) cylinder. Define
\[
 D_{J,X}(u)=\sum_p\sum_{v:\,d(v)\le X}
                 \lambda_{p,J}(v)\mathbf1_v(u).
\]
Telescoping gives the exact tail supremum at every mature prefix. Every other nonnegative prefix-increment envelope dominating each bank at every depth has cumulative branch value at least \(F_{p,J}\) there. Thus these increments attain the least total Haar price among such pointwise envelopes. Telescoping followed by monotone convergence gives
\[
 \sum_{p,v}\lambda_{p,J}(v)\mu(v)=\int W_J\,d\mu .
\]
Indeed \(\lim_a\sup_j=\sup_j\lim_a\) here: both operations are suprema of this nondecreasing family. There is no assumption that an individual bank attains the supremum.

From (2), a bad-rule hit in any tail bank has \(D_{J,X}(u)>\delta\). Let \(A\subseteq V\) be a finite union of the actual rule cylinders. Each \(v\setminus A\) is periodic, so, for fixed \(v\), its count through \(X\) divided by \(X\) tends to \(\mu(v\setminus A)\). If \(d(v)\le X\), its normalized count is bounded by that of \(v\), which is at most \(2/d(v)\). If \(d(v)>X\), the term is zero. Consequently dominated convergence for the series gives
\[
  \lim_{X\to\infty}\frac{1}{X}
     \sum_{u\le X,\ u\notin A}D_{J,X}(u)
   =\int_{\widehat{\mathbb Z}\setminus A} W_J\,d\mu. \tag{3}
\]
There is no factor involving the period of \(A\).

Take \(A\) to be the union of all unactivated rules in banks \(j<J\). The finite-prefix activated union differs from \(A\) on the integers at only finitely many points. All other hits outside \(A\) are good tail hits or satisfy (2). Therefore the upper density is at most
\[
 \mu(A)+C\sum_{j\ge J}e^{-cn_j}
       +\delta^{-1}\int_{\widehat{\mathbb Z}\setminus A} W_J\,d\mu.
\]
Now increase \(J\): \(A\uparrow V\), the exponential tail vanishes, and the last integral converges by domination by \(W_{J_0}\). The lower density is at least the width of every finite union of rules, giving (1). Partial summation gives the logarithmic-density consequence.

## 3. A strict fixture: harmonic individual prices, vanishing common price

Use \(n_j=j+2\), \(k_j=1+\lfloor\log_2 j\rfloor\), and give all \(n_j\) groups the test \(0\bmod 2^{k_j}\). Also give each group a private prime \(r_{j,i}>100\) with the test zero, all such primes distinct. Bank \(j\) has the two rules with zero phase and moduli \(2^{j+1}\) and \(\prod_{i\le n_j}r_{j,i}\). Take \(s=1,\ q=1/4,\ \beta=3/4,\ \alpha=1\). Kept mean occupancy is at most \(2^{-k_j}/n_j+1/101<1/4\); the product rule is good but the pure \(2\)-power rule is not. No fixed pointwise cap can give uniformly many surviving witnesses on the latter row as \(j\to\infty\).

Only prime 2 has excess loss. Individual prices \((1-1/n_j)2^{-k_j}\) have divergent sum (each dyadic block contributes a positive constant). The common envelope is bounded by \(\mathbf1_{0\bmod 2^{k_J}}\), giving tail cost at most \(2^{-k_J}\to0\). Thus the result cannot be replaced by summing individual losses after the same pruning. This fixture separates the certificates, not the original density conjecture from any earlier theorem.

A second useful regime is a finite set of implicated primes with bounded envelope. If its normalized excess vanishes almost everywhere *outside* \(V\), then persistent large collisions inside \(V\) cost nothing in (1); it is not necessary to discard all such collisions or demand that their absolute price tend to zero.

The remaining structural question is whether arbitrary rules admit a bank decomposition with a fixed occupancy gap and an envelope small off their union. The proof neither supplies this decomposition nor rules it out. In particular a late singleton cannot be hidden merely by bounding its unactivated Haar cost; a witness must arise at a depth dividing its actual rule modulus.

## Exact replay

This finite check exercises nested and duplicate marks, uneven bank sizes, all caps 1–3, and one relative periodic guard. It checked 122,880 prefix counts and 1,536 pairs of absolute and relative telescope identities using scaled integers. Plain JavaScript:

```js
let seed=17, pc=0, ac=0;
const R=m=>(seed=(Math.imul(seed,1664525)+1013904223)>>>0)%m;
const ok=b=>{if(!b)throw Error("identity")};
for(let z=0;z<512;z++){
  const s=1+z%3;
  const B=[3,4,6].map(n=>Array.from({length:n},()=>
    Array.from({length:1+R(5)},()=>{let d=1+R(4);return [d,(R(10007)>>>2)%2**d]})));
  const hits=(g,x,d)=>g.filter(([a,b])=>a<=d&&x%2**a===b);
  const raw=(G,x,d)=>G.filter(g=>hits(g,x,d).length).length;
  const kept=B.map(G=>G.map((g,i)=>g.filter(([d,x])=>
    G.map((h,k)=>[Math.min(Infinity,...hits(h,x,d).map(([a])=>a)),k])
      .filter(([a])=>isFinite(a)).sort(([a,i],[b,j])=>a-b||i-j)
      .findIndex(([,k])=>k===i)<s)));
  for(let j=0;j<B.length;j++)for(let x=0;x<16;x++)for(let d=0;d<=4;d++){
    ok(raw(kept[j],x,d)===Math.min(s,raw(B[j],x,d)));pc++;
  }
  for(let J=0;J<B.length;J++){
    const F=(x,d)=>Math.max(...B.slice(J).map(G=>12/G.length*Math.max(0,raw(G,x,d)-s)));
    let A=0,C=0,Ar=0,Cr=0;
    for(let x=0;x<16;x++){A+=F(x,4);if(x%4!==1)Ar+=F(x,4)}
    for(let d=1;d<=4;d++)for(let x=0;x<2**d;x++){
      const a=F(x,d)-F(x,d-1);ok(a>=0);C+=a*16/2**d;
      for(let y=x;y<16;y+=2**d)if(y%4!==1)Cr+=a;
    }
    ok(A===C&&Ar===Cr);ac++;
  }
}
console.log({pc,ac});
```
