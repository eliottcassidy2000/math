# Erdős #930: bounded rational dilations have primitive prime witnesses

**PROVED in the stated family; FINITE-EXACT replay below.** [Erdős #930](https://conjectures.io/problems/erdos930-erdos-930) remains open. The earlier [log-mass cut](erdos930_proper_interval_prime_mass_cut_erdos_20261211.md) cannot detect many balanced configurations. Here a finite denominator coordinate separates the large primes even when the marginal log masses are equal to leading order.

Fix \(r\), positive integers \(c_1,\dots,c_r\), \(A\ge1\), and \(0<\delta<1\). Let \(I_i=(a_i,b_i]\cap\mathbb Z\) be disjoint nonempty positive blocks. Let \(H=\max_i(b_i-a_i)\). Suppose the whole of \(I_i\), including its real endpoints, lies in \(c_iY+[-AH,AH]\), where \(Y\to\infty\), \(H\le Y^{1-\delta}\). No lower bound on the ratio of the shortest length to \(H\) is imposed. Any fixed family of positive rational center ratios can be put in this form by rescaling \(Y\).

**Conclusion.** If \(H\ge Y^{1/5+\epsilon}\) for fixed \(\epsilon>0\), the product has \(\gg H\) distinct primes of valuation **one**, uniformly in the offsets and block lengths. In particular it is not a perfect power. There is also an elementary bound for high exponents: for fixed \(e_0\ge2\) and \(H\ge Y^{1/(e_0+1)+\epsilon}\), each exponent \(e\ge e_0\) has \(\gg H\) distinct prime witnesses (the witnesses need not have valuation one). Constants may depend on the fixed parameters.

## 1. Exact transfer to one integer span

Put \(D=\operatorname{lcm}(c_1,\ldots,c_r)\) and \(d_i=D/c_i\). Map integer \(n\in I_i\) to address \(z=d_in\), and let \(m(z)\) be the number of preimages. All addresses lie between \(DY-ADH\) and \(DY+ADH\). Choose \(T=(2AD+D+1)H\); then \(p>T\) divides neither any \(d_i\) nor two distinct addresses. For the original product \(P\), if \(p>T\) divides an address \(z\), the exact identity is
\[
                   v_p(P)=m(z)v_p(z).                         \tag{1}
\]
If \(p>T\) divides no address, then \(v_p(P)=0\). In particular, a singleton address with \(v_p(z)=1\) supplies a private valuation-one prime regardless of how many other blocks have comparable log mass.

Partition the real address span by the \(2r\) block endpoints \(d_i a_i,d_i b_i\), with half-open cells \((u,v]\). On one cell the active scaled block intervals are fixed, and an active \(i\) contributes to \(m(z)\) iff \(d_i\mid z\). Thus \(m\) is a function of \(z\bmod D\) on each cell.

There is a cell of length \(\gg_r H\) with an active block: the image of a longest block has length at least \(H\) and is cut into at most \(2r-1\) cells. On that cell take an active coefficient \(c_j\) of largest value. Every address \(z=d_jn\) with \(\gcd(n,c_j)=1\) has \(m(z)=1\). Indeed the rational number \(z/D=n/c_j\) has reduced denominator \(c_j\). Another representation \(z/D=n_i/c_i\) would need \(c_j\mid c_i\); maximality forces equality, and disjointness prohibits two active intervals of the same coefficient. These addresses occupy \(\varphi(c_j)/D\) of the cell up to a bounded endpoint error. In particular
\[
       |\{z:m(z)=1\}|\gg H,\qquad N_e:=|\{z:e\nmid m(z)\}|\gg H\quad (e\ge2).       \tag{2}
\]
Very short finite cells need not contain a primitive address: \(\{Y\}\) and \(\{2Y\}\) produce the same address. The argument uses a fixed positive density over a long cell, not a finite pointwise assertion.

## 2. Quantitative witness law

In fact for every integer \(e\ge2\), uniformly,
\[
 \sum_{\substack{p>T\\ e\nmid v_p(P)}}\log p
    = N_e\log(Y/T)+O\bigl(H(\log Y)^{1/3}\bigr)
       \quad (H\ge Y^{1/5+\epsilon}).                         \tag{3}
\]
The same formula with \(N_e\) replaced by the singleton count holds for primes of valuation exactly one. The role of \(Y\) rather than \(DY\) in the main term only costs \(O(H)\).

To see the log-mass estimate, let \(S\) denote the set of addresses counted by \(N_e\), or the singleton set. In either case \(S\) is a union of a bounded number of residue classes modulo \(D\) restricted to the half-open cells. For \(p\nmid D\), each \(p^k\) intersects a chosen residue in exactly one class modulo \(Dp^k\). Its count is \(|S|/p^k+O(1)\) since endpoints and the number of pieces cost a bounded floor error. The fixed primes dividing \(D\) contribute \(O(H+\log Y)\): a multiple count over the whole span is \(O(H/p^k+1)\), and there are finitely many such primes. Summing with weights \(\log p\) up to \(T\), truncating prime powers at the top of the address span and using the Mertens sum, gives
\[
 \sum_{z\in S}\sum_{p\le T} v_p(z)\log p=|S|\log T+O(H).
\]
Here \(\pi(T)\log Y=O(H)\) since \(T\asymp H\ge Y^{1/5+\epsilon}\). The tails of the geometric sums cost \(O(H)\) as well. The same proof works whenever \(H\) is bounded below by a fixed positive power of \(Y\). The total product log on \(S\) is \(|S|\log Y+O(H)\), proving that the log mass for \(p>T\) is \(|S|\log(Y/T)+O(H)\).

In this one span the number of addresses hit by \(p^2\) for some \(p>T\) is \(O(H/(\log Y)^{2/3})\). Apply [Tolev, Lemma 2](https://arxiv.org/pdf/math/0505326#page=6) with base \(x=\lfloor DY-ADH\rfloor-1\asymp Y\), \(R=(\log x)^{2/3}\) and chunk length \(h=\lceil 2R x^{1/5}\log x\rceil\). The address span takes \(O(H/h+1)\) chunks at starts in \([x,2x]\). The lemma's denominator cutoff \(h\log x/R<T\) for large \(Y\), and the relevant primes are at most \(2\sqrt{x}\). Each denominator hits at most one address. Thus the entire log mass from exceptional positions is \(O(H(\log Y)^{1/3})\). On all other positions, (1) identifies the desired primes exactly (and each one is counted once). Both the deleted prime-power log masses and any additional witness masses from exceptional positions are at most this error. Finally \(\log(Y/T)\ge(\delta/2)\log Y\) for large \(Y\), so (2) and (3) imply the stated counts.

**Elementary high-exponent version.** Work only in the singleton set and delete addresses with \(p^e\mid z\) for some \(p>T\). For any cofactor \(k\le (DY+ADH)/T^e\), at most one value \(kp^e\) lies in the address span: consecutive possible bases above \(T\) have power gaps greater than \(T\) for \(e\ge2\). Thus at most \(O(Y/T^e)=o(H)\) addresses are lost, uniformly for \(e\ge e_0\) when \(H\ge Y^{1/(e_0+1)+\epsilon}\). Any remaining large prime in a singleton has valuation between \(1\) and \(e-1\) in the product. The same log-mass calculation gives \(\gg H\) witnesses, now without the square-divisor theorem.

## 3. The balanced doubling example

For even \(H\), take \((Y,Y+H]\) and \((2Y,2Y+H]\), with integer \(Y\) and the same size hypotheses. The large-prime log masses of the original blocks agree up to \(O(H)\), so the marginal cut has no leading-order excess. After clearing the denominator, the first block lands on even addresses in \((2Y,2Y+2H]\); the second lands on all addresses in \((2Y,2Y+H]\). There are \(H/2\) double addresses, \(H\) singleton addresses (odd points in the low segment and even points in the high segment), and \(3H/2\) occupied addresses. The leading coefficient in (3) is \(H\) for squares and \(3H/2\) for each higher exponent.

The argument uses fixed rational resonance, not a rational approximation with growing denominators. If \(D\) grows, the prime cutoff and the number of residue cells grow too. Extending this to general block starts would require a different treatment of high-denominator share events.

## 4. Exact finite replay

Run the following as a Node.js script. It tests 4,000 reproducible disjoint-block lists with coefficients at most eight, verifying the valuation identity against direct factorization. It checked 82,982 large-prime valuations, 6,389 genuinely shared primes, 663,856 modular exponent decisions, and 74,433 primitive address occurrences. Two tiny finite lists had no address supplied by the unit-cell rule, as the finite warning permits. The replay tests the transfer and cells, not the asymptotic square-divisor estimate.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let seed=20261211;
const next=(m)=>(seed=(Math.imul(1664525,seed)+1013904223)>>>0)>>>0;
const pick=m=>Math.floor(next()/2**32*m);
function factors(n, f){
  for(let p=2;p*p<=n;p+=(p===2?1:2))if(n%p===0){
    let e=0;do{e++;n/=p}while(n%p===0);f(p,e);
  }
  if(n>1)f(n,1);
}
let cases=0,primeChecks=0,shared=0,divisibilityChecks=0,cellChecks=0,noUnitCell=0;
for(let rep=0;rep<4000;rep++){
  const Y=10000+pick(30000),r=2+pick(6),blocks=[],a=new Map(),m=new Map();
  for(let i=0;i<r;i++){
    const c=1+pick(8),l=c*Y+pick(31)-15,u=l+1+pick(17);
    if(blocks.every(([,,v,w])=>w<=l||u<=v))blocks.push([c,0,l,u]);
  }
  const D=blocks.reduce((d,[c])=>d*c/gcd(d,c),1);
  for(const b of blocks)b[1]=D/b[0];
  for(const [,d,l,u] of blocks)for(let n=l+1;n<=u;n++)m.set(d*n,(m.get(d*n)||0)+1);
  const zs=[...m.keys()],T=Math.max(D,Math.max(...zs)-Math.min(...zs));
  const ends=[...new Set(blocks.flatMap(([,d,l,u])=>[d*l,d*u]))].sort((x,y)=>x-y);
  let singles=0;
  for(let i=1;i<ends.length;i++){
    const l=ends[i-1],u=ends[i];
    const active=blocks.filter(([,d,v,w])=>d*v<=l && u<=d*w).sort((x,y)=>y[0]-x[0]);
    if(!active.length)continue;
    const [c,d]=active[0];
    for(let k=Math.floor(l/d)+1;k<=Math.floor(u/d);k++)if(gcd(k,c)===1){
      if(m.get(d*k)!==1)throw Error("nonprimitive cell");
      singles++;cellChecks++;
    }
  }
  if(!singles)noUnitCell++;
  for(const [,,l,u] of blocks)for(let n=l+1;n<=u;n++)
    factors(n,(p,e)=>{if(p>T)a.set(p,(a.get(p)||0)+e);});
  const got=new Map(),raw=new Map();
  for(const [z,k] of m)factors(z,(p,e)=>{if(p>T){
    if(got.has(p))throw Error("cutoff failed");
    got.set(p,k*e);raw.set(p,[k,e]);if(k>1)shared++;
  }});
  if(a.size!==got.size)throw Error("missing primes");
  for(const [p,e] of a){
    if(got.get(p)!==e)throw Error("wrong multiplicity");
    for(let k=2;k<=9;k++){
      const [multiplicity,addressPower]=raw.get(p);
      if((e%k===0)!==(addressPower%(k/gcd(k,multiplicity))===0))throw Error("wrong power");
      divisibilityChecks++;
    }
    primeChecks++;
  }
  cases++;
}
console.log({cases,primeChecks,shared,divisibilityChecks,cellChecks,noUnitCell});
```
