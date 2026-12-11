# Inverse-totient retention through 3-valuation nine

**Proved, exact finite certificate.** All five dyadic inverse-totient retention ratios hold for every odd \(D\) with \(v_3(D)\le9\), without restrictions on the other valuations. This extends [Gauss's valuation-eight certificate](https://github.com/eliottcassidy2000/math/blob/4cf0999896fa8a07dd2e26bb650057a9e72cac3a/05-knowledge/results/gauss_erdos51_eighth_adaptive_frozen_terminal_chart_20261211.md) and the [seventh rung](erdos51_seventh_frozen_terminal_chart_erdos_20261211.md). It does not decide the least inverse ratio of [Erdős #51](https://conjectures.io/problems/erdos51-erdos-51) or Carmichael's conjecture.

Let \(A(m)=|\varphi^{-1}(m)|\), and let \(j\) count the initial absent prefix of \(5,17,257,65537\) in \(D\). The bound is
\[
 A(2^{k+h}D)\ge \left\lceil \frac{2^{j+1}}{2^{j+1}+1}A(2^kD)\right\rceil
 \qquad(k,h\ge0).
\]

## Two donors for the only exceptional pairs

Keep the absorber coordinates \(3,7,43,1033,13,19\). Let \(U\) be the union of terminal primes from the valuation-eight proof:
\[
 U=\{37,109,229,547,2029,3613,883,313,14197,5419\}.
\]
For a set \(F\subseteq U\) of frozen high primes put \(d(F)=\sum_{p\in F}v_3(p-1)\). At cutoff \(9-d(F)\), the simple-terminal chart \(U\setminus F\) passes for **23 of the 25** sets with \(d(F)\le2\). The two remaining cases each have exactly two failing saturated profiles before repair:
- \(F=\{547,313\}\): add \(9829=1+4\cdot3^3\cdot7\cdot13\).
- \(F=\{2029,14197\}\): add \(13183=1+2\cdot3\cdot13^3\).

Both primes are outside every moving chart used in the valuation-eight proof. The second repair uses an odd debit with a third power of 13, which is missed by a donor search restricted to squarefree or exponent-two absorber debts. The repaired 25 charts pass **299,014 saturated residual rows and 4,784,224 row-mask checks**.

## Freeze new donors first

Partition odd roots by the exact exponents of the two new donors; if either has exponent at least two, remove their fixed contributions. At least one factor of 3 is spent, so the reduced odd part has valuation at most eight. The valuation-eight proof applies without moving either donor; any exponent-one contribution can be fixed as well. This handles all high cases for the new donors without adding them to the freeze-set census.

Otherwise both new donors are simple or absent. Partition by the set \(F\) of old \(U\)-primes of exponent at least two and by their exact powers. Remove those powers, shifting the dyadic grade by their total \(v_2(p-1)\). The 3-debit is exactly \(d(F)\), because \(p\ne3\) on \(U\). If \(d(F)\ge3\), use the six-stage ladder, whose moving chart primes avoid both \(U\) and the new donors. If \(d(F)\le2\), use the indicated repair chart. All its terminals are simple in the partition, and none is frozen. A terminal that is not moved by the selected chart is fixed in the external base. In each branch the remaining odd budget divides the original one, so the original absent Fermat prefix remains absent. Summing the branch inequalities and then rounding proves the claim.

## Exact replay

Use the integer function `audit(term, lim)` from Gauss's pinned replay (everything in its JavaScript block before `const B=`). It checks all saturated absorber residuals and all 16 Fermat masks using grade-specific prefix boxes. Here is the full new driver, including primality, generation of freeze sets, and independent row-count checks. The two repaired cap-seven charts were also tested by direct support enumeration without prefix boxes.

~~~javascript
const U=[37,109,229,547,2029,3613,883,313,14197,5419];
const Q=[3,7,43,1033,13,19];
const old=new Set([...Q,...U,73,6553,1093,79,6199,4903,457,157,24793,127,
                   5,17,257,65537]);
const ck=b=>{if(!b)throw Error("certificate failed")};
function val(a,p){let n=0;while(a%p===0){a/=p;n++}return n;}
for(const p of [...U,9829,13183]){
  ck(val(p-1,3)>=1);
  for(let a=2;a*a<=p;a++)ck(p%a!==0);
}
ck(!old.has(9829)&&!old.has(13183));
const frozen=[[]];
for(let i=0;i<U.length;i++){
  const a=U[i], d=val(a-1,3);
  if(d<=2)frozen.push([a]);
  for(let j=i+1;j<U.length;j++)
    if(d+val(U[j]-1,3)<=2)frozen.push([a,U[j]]);
}
ck(frozen.length===25);
let rows=0;
for(const F of frozen){
  const lim=9-F.reduce((s,p)=>s+val(p-1,3),0);
  const term=U.filter(p=>!F.includes(p));
  const first=F.includes(547)&&F.includes(313);
  const second=F.includes(2029)&&F.includes(14197);
  if(first||second){
    ck(audit(term,lim)[0]===2);
    term.push(first?9829:13183);
  }
  const [bad,n]=audit(term,lim);
  const expected=(lim+1)*Q.slice(1).reduce((w,q)=>
    w*(2+[...Q,...term].reduce((s,p)=>s+val(p-1,q),0)),1);
  ck(n===expected && bad===0);
  rows+=n;
}
ck(rows===299014);
~~~

The remaining challenge for this lane is to make the freeze-set catalogue uniform in the valuation cap, or replace unweighted retention by a condition that actually controls the prime support of a smallest inverse. Neither follows from this finite step.
