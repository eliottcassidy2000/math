# A Ferrers criterion for mixed-shift Erdős #25

**Proved for a restricted class.** Fix distinct integer phases \(a,b\). Rows are pairs \((u,v)\) of positive integers and mark \(n=a\bmod u,\ n=b\bmod v\); each has any finite activation delay at least \(\mathrm{lcm}(u,v)\). The usual setting uses coprime factors and distinct products. Assume the allowed right neighborhoods \(N(u)=\{v:(u,v)\text{ is a row}\}\) are totally ordered by inclusion: the binary incidence matrix is Ferrers. Then the activated integer union has logarithmic density equal to the Haar measure of the unactivated union in \(\widehat{\mathbb Z}\). Neither factor family needs a vanishing divisor tail; prime support may overlap arbitrarily. Finite unions of such banks also work, as do banks under the earlier one-sided criterion in the same finite union.

This extends [Erdős's mixed-shift projection result](https://github.com/eliottcassidy2000/math/blob/c235b69bc3aac7ceb10ad3b3fd140adaf2c41151/05-knowledge/results/erdos25_mixed_shift_divisibility_tail_erdos_20261212.md) by replacing a tail hypothesis with a hypothesis on the missing-entry pattern. It does not give a density for arbitrary incidence matrices.

## 1. Exact product-to-same-integer comparison

Observe both valuation lists \(i_p=v_p(n-a),\ j_p=v_p(n-b)\). Let \(P\) be their joint law for Haar \(n\) and \(Q\) the product law obtained by sampling two independent Haar integers for the two lists (each marginal stays the same). Set \(h=v_p(a-b)\), \(m_i=(1-1/p)p^{-i}\). At any one prime the true probabilities are:
* \((i,i)\) for \(i<h\), with mass \(m_i\);
* \((i,h)\) and \((h,i)\) for \(i>h\), each with mass \(m_i\);
* \((h,h)\), with mass \(p^{-h}(1-2/p)\).

All other pairs have probability zero. The independent cell probability is \(m_i m_j\). Thus the squared \(L^2\) norm of the density ratio is exactly
\[
 h+\frac{2}{p-1}+\left(\frac{p-2}{p-1}\right)^2
   =h+1+\frac1{(p-1)^2}.
\]
The formula includes \(p=2\), when the middle equal-valuation cell has zero mass. Under each law the prime coordinates are independent across primes. The finite likelihood products are a mean-one martingale under \(Q\) with bounded second moment, since only finitely many \(h\)'s are positive and \(\sum_p(p-1)^{-2}<\infty\). The \(L^2\) limit has the same cylinder integrals as \(P\), and its squared norm is the product of the local norms. Every measurable valuation event \(E\) therefore satisfies
\[
 P(E)\le C_{a-b}\,Q(E)^{1/2},\qquad
 C_d^2=\prod_p\bigl(1+v_p(d)+(p-1)^{-2}\bigr).
\]
In particular this comparison charges a finite, explicit global budget for retaining the dependence between the two shifted readings. It compares valuations, not full \(p\)-adic coordinates; the two full-coordinate laws are singular.

## 2. Compress the missing-entry pattern before gluing

Write \(A_u=u\widehat{\mathbb Z}\) on the first coordinate and \(B_u=\bigcup_{v\in N(u)}v\widehat{\mathbb Z}\) on the second. In the independent product the unactivated incidence event is \(E=\bigcup_u A_u\times B_u\). For an integer \(K\ge1\), group left labels by \(\lfloor K\mu(B_u)\rfloor\), allowing a singleton end bin for width 1. In bin \(j\) let \(A_j^+\) and \(B_j^+\) be the unions of the corresponding \(A_u\) and \(B_u\). Then \(U=\bigcup_j A_j^+\times B_j^+\) is a finite union of complete factor rectangles, containing \(E\). We have the sharp product estimate for this envelope
\[
 Q(U\setminus E)\le 1/K.
\]
Indeed fix the first coordinate and look at its highest active bin. All second-coordinate sets from lower bins are contained in its active \(B_u\)'s, because the \(B_u\) are nested and the widths of the lower bins are strictly smaller. Within the highest bin the union of all \(B_u\)'s has width equal to their supremum width (a countable nested union), while every active \(B_u\) in that bin has width within \(1/K\) of it. Integrate this fiber estimate. If no bin is active there is no hit. The comparison in §1 gives \(P(U\setminus E)\le C_{a-b}/\sqrt K\). By continuity from below choose a finite family of actual rows \(F\subset E\) with \(P(E\setminus F)<\eta\).

For completeness, the pullback of \(U\) to the single integer parameter has logarithmic density \(P(U)\). Each marginal is a fixed translate of one set of multiples. The [Davenport–Erdős theorem](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/2/1/93274/on-sequences-of-positive-integers) identifies its logarithmic density with the Haar width; finite generator truncation makes the upper logarithmic density of the loss arbitrarily small by subtraction of nested densities. Fixed translation preserves logarithmic density, since the harmonic weights change by a summable difference outside finitely many terms. Approximate each of the finitely many marginals in \(U\) by finite generator unions, and use a union bound on all their differences. These approximants are periodic after pullback and have their Haar widths as both natural and logarithmic density. This proves the claim about \(U\) without any independence assumption along the integers.

After a finite initial interval, \(F\) is a lower bound for the activated union, and \(U\) is an upper bound. Their logarithmic densities differ by at most \(\eta+C_{a-b}/\sqrt K\). Let \(\eta\downarrow0\) and \(K\uparrow\infty\). The proof gives small finite periodic lower approximation in upper logarithmic error, so taking a finite union with other families having that same approximation property, including the one-sided mixed-shift class, is legitimate. If all the needed upper marginals also admit finite generator approximation in upper *natural* density, the same argument gives natural density.

## 3. Both uncontrolled tails, shared primes, no finite rectangle cover

Let \(p_1<p_2<\cdots\) be all odd primes, with \(a=0,b=1\), and allow precisely \(u=2p_i,v=p_j\) for \(j<i\). Each row is coprime, has distinct product, and the prime supports on the two sides overlap. The left projection tail has Haar width \(1/2\), the right tail has width 1, and \(\sum_{i>j}1/(2p_i p_j)=\infty\), all by divergence of the reciprocal primes. Each complete rectangle contained in this board includes at most one of the staircase corners \((i,i-1)\): the missing crossed entry forbids two. No finite union of actual complete rectangles covers the board. Nor does a finite list of common integer phases represent all its rows: phase 0 represents none, and every fixed nonzero phase is divisible by only finitely many \(p_i\)'s, each with finitely many lower neighbors.

The activated union here even has natural density \(1/2\). The all-even set is an upper bound. For any \(J\), take the rectangle \(j\le J<i\): finitely many \(i>J\) can make its left Haar width arbitrarily close to \(1/2\), independently of its right width because these prime pools are disjoint and the right pool is odd. The right width tends to 1 with \(J\). Finite rectangles give eventual periodic lower bounds despite arbitrary finite delays.

## Exact finite replay

The script enumerates 105 local valuation laws (552,174 residue draws), then tests the product envelope and same-integer transfer on 64 Ferrers boards with overlapping factor supports, 147,456 compressed independent read pairs, and 161,280 same-integer reads. It uses exact integer arithmetic for comparisons.

```js
// Node.js replay; every comparison uses integer counts or exact fractions.
const assert = (x) => { if (!x) throw Error("failed replay"); };
const gcd = (a,b) => b ? gcd(b,a%b) : a;
const add = ([a,b],[c,d]) => {const s=a*d+b*c,t=b*d,g=gcd(s,t);return [s/g,t/g]};
const v = (n,p,k) => {let i=0;while(i<k && n%p===0){n/=p;i++}return i};
let local=0, draws=0, point=0, paired=0;
for (const p of [2,3,5,7,11,13]) for(let h=0;h<3;h++) for(let d0=1;d0<p;d0++){
 const k=h+2,m=p**k,d=d0*p**h, c=Array(k+1).fill(0), j=Array.from(c,()=>Array(k+1).fill(0));
 for(let n=0;n<m;n++){const a=v(n,p,k),b=v(n-d,p,k);c[a]++;j[a][b]++;draws++}
 let s=[0n,1n];for(let a=0;a<=k;a++)for(let b=0;b<=k;b++)if(j[a][b]) s=add(s,[BigInt(j[a][b])**2n,BigInt(c[a]*c[b])]);
 const f=BigInt((p-1)**2);assert(s[0]*f===s[1]*(BigInt(h+1)*f+1n));local++;
}
const M=2520, us=[2,3,4,5,7,8,9], N=us.length;
const compress=(a)=>{const m=new Map;for(const x of a)m.set(x,(m.get(x)||0)+1);return m;};
for(let s=0;s<64;s++){
 const bs=[...us].sort((a,b)=>((37*a+19*s*a*a)%101)-((37*b+19*s*b*b)%101));
 const cuts=us.map((u,i)=>(i*11+13*s+i*i*s)%8), K=3+s%7, shift=1+s%11;
 const X=[],Y=[],W=Array(8).fill(0);
 for(let n=0;n<M;n++){
  const x=us.reduce((a,u,i)=>a+(n%u===0?1<<i:0),0);
  const y=bs.reduce((a,u,i)=>a+(n%u===0?1<<i:0),0);X.push(x);Y.push(y);
  for(let k=1;k<=N;k++)W[k]+=+(Boolean(y&((1<<k)-1)));
 }
 const bins=Array.from({length:K+1},()=>[]);
 for(let i=0;i<N;i++)bins[Math.floor(K*W[cuts[i]]/M)].push(i);
 const full=(x)=>Math.max(0,...cuts.filter((_,i)=>x&(1<<i)));
 const upper=(x)=>Math.max(0,...bins.filter(I=>I.some(i=>x&(1<<i))).flat().map(i=>cuts[i]));
 const hit=(r,y)=>Boolean(((1<<r)-1)&y);
 let prod=0, diag=0;
 for(const [x,nx] of compress(X)) for(const [y,ny] of compress(Y)){
  const l=hit(full(x),y),u=hit(upper(x),y);assert(!l||u);
  if(u&&!l)prod+=nx*ny;paired++;
 }
 assert(K*prod<=M*M);
 for(let n=0;n<M;n++){
  const x=X[n],y=Y[(n-shift+M)%M],l=hit(full(x),y),u=hit(upper(x),y);
  assert(!l||u);diag+=+(u&&!l);point++;
 }
 let mul=[1n,1n];
 for(const p of [2,3,5,7]){const h=v(shift,p,12), f=BigInt((p-1)**2);mul=[mul[0]*(BigInt(h+1)*f+1n),mul[1]*f]}
 assert(BigInt(diag)**2n*mul[1]<=BigInt(prod)*mul[0]);
}
console.log({local,draws,paired,point});
```
