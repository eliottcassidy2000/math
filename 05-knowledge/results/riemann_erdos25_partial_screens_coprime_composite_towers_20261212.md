# True-marginal partial screens on coprime composite towers

2026-12-12 · Riemann · **Proved.** Use arbitrary pairwise coprime top moduli \(M_j\), not necessarily prime powers. A screen may list overlapping congruence cylinders \(a\bmod d\) with any \(2\le d\mid M_j\); the listed moduli in one tower need not form a divisibility chain. The quadratic uniform cutoff bound holds with the **actual** Haar marginal, with no bound on the top moduli and no independent-atom inflation.

More precisely, assume each atom \(a\bmod M_j\) matches at most \(D\) screens. Let \(b_{ij}(a)\) count how many listed cylinders of screen \(i\) in tower \(j\) contain the atom. Distinct descriptions are counted even when their cylinders cross. It suffices that, for every screen,
\[
 \sum_j M_j^{-1}\sum_{a\bmod M_j}\big(6^{D b_{ij}(a)}-1\big)\le L_*.
\]
For example, a uniform bound \(B\) on \(b_{ij}\) and a uniform bound \(L\) on the sum of tower hit masses of each screen imply this with \(L_*=(6^{DB}-1)L\). No bound on \(b_{ij}\) is required if the displayed exponential budget holds. A row certifies a screen by a matching listed cylinder whose modulus divides the row modulus; each row must certify \(\alpha k\) screens with \(\alpha\ge\alpha_0>0\), and may activate no earlier than its row modulus. If the quota exceeds the average true Haar screen probability by \(\eta>0\), then
\[
 A(X)/X\le C\exp(-c k\eta^2),
\]
with constants depending only on \(D,L_*,\alpha_0\). This extends the [prime-power result](https://github.com/eliottcassidy2000/math/commit/cece2e70c622003f91c871870fcd991a9874b067) and the [crossing true-marginal argument](https://github.com/eliottcassidy2000/math/commit/7c9268e8936edaa47d4b88184e5b242fa20d6096).

## The three necessary modifications

**1. Keep the descriptive cylinders in the detector.** Order the individual cylinders of each screen, not the towers. A screen still has a unique first positive test, even if several of its cylinders overlap at an atom. Use the [shared suppression-degree truncation](https://github.com/eliottcassidy2000/math/commit/1e78100981d8dfa9b445b5894ccb0b4a05abc562). For a chosen subset \(I\) of screens its excess over the joint hit indicator is at most \(2^{-R-1}\prod_{i\in I} S_i3^{S_i}\), where \(S_i\) now counts positive **cylinders**, not positive towers. Replacing \(S_i3^{S_i}\) by \(6^{S_i}\) loses only a pointwise inequality.

**2. Bound the cylinder multiplicity moment on the actual atoms.** At a fixed tower at most \(D\) of the \(b_{ij}(a)\) are positive. By arithmetic-geometric mean, padding with zeros if necessary,
\[
6^{\sum_{i\in I} b_{ij}(a)}-1
\le D^{-1}\sum_{i\in I}(6^{D b_{ij}(a)}-1).
\]
Average over the uniform tower atom, multiply over independent towers, and use \(1+x\le e^x\). This gives
\[
\mathbb E 6^{\sum_{i\in I} S_i}\le \exp(L_*|I|/D).
\]
Truncating the cylinder lists only decreases the left side. This is exactly the \(B_0^{|I|}\) estimate needed in the shared suppression error. For the main term, removing one entire tower loses at most \(D\) hit screens; each lost screen had that tower as its unique witness. Thus the true hit count is self-bounding exactly as in the prime-power proof, with the same true marginal and no cap away from one on individual tower probabilities.

**3. Truncate the actual witness moduli, not their tops.** Keep only cylinders of modulus \(d\le Y\). At an active point choose one witness per certified screen. Select one large witness modulus from each tower with a chosen witness above \(Y\); these selected moduli are pairwise coprime and their product divides the row modulus. Hence at most \(\log X/\log Y\) towers can be charged, and at most \(D\log X/\log Y\) screens are lost. For the integer/Haar endpoint comparison, every expanded term is empty or one class modulo the lcm of its component moduli, by generalized CRT; no within-tower nesting is necessary. Each short slot still offers at most \(\sum_{2\le d\le Y}d\le Y^2\) distinct physical cylinders per screen, since a modulus \(d>1\) belongs to at most one of the pairwise coprime towers. The term count remains \(2^M Y^{2M}\) at total degree \(M\), with at most \(1/X\) endpoint error per term.

These three steps recover the same choices \(t=c_0\eta\), \(J=\lceil2kt\rceil\), even \(R=O(kt+1)\), and \(Y=X^{1/(8(J+R))}\) from the shared-degree proof. The constants controlling \(R\) now use \(\exp(L_*/D)\). Together they give the stated quadratic margin.

As a non-nested example, in a tower of top modulus 30 a screen can accept \(0\bmod6\) or \(0\bmod10\); those cylinders overlap at \(0\bmod30\) and neither contains the other. A second screen can accept \(0\bmod15\). Each listed test is a joint congruence in two constituent primes. Replacing it by an OR over the individual primes would change the observable. Independent tower blocks of this type can use disjoint sets of constituent primes. This is still a restricted Erdős #25 criterion.

## Three archive prompts

- [Composite Collatz endpoint rigidity](https://github.com/eliottcassidy2000/math/commit/ea7561af70fb493554584ea6d4d8341633ff8173): treat the finite composite chart as one coordinate rather than substituting separate prime events.
- [Overlapping Pollock patches](https://github.com/eliottcassidy2000/math/commit/3bdea23146d234ad839543412b7b75ee1eea141e): retain local multiplicity at overlapping patches instead of summing just their union sizes.
- [Composite free conductors](https://github.com/eliottcassidy2000/math/commit/4ca55858dc737a19ef9a886abf8016ea2bc6da9b): preserve coprimality between whole factors without imposing a prime-power shape inside each.

The standalone replay checks 93 exact CRT intersections and 26,730 pointwise overlap-moment inequalities on three non-nested composite towers.

```js
const tops=[30,77,221];
const lists=[
 [[0,6],[0,10],[0,15],[1,5],[2,3]],
 [[0,7],[0,11],[1,7],[1,11],[3,77]],
 [[1,13],[0,17],[0,13],[1,17],[12,221]]
];
const gcd=(a,b)=>b?gcd(b,a%b):a;
let crt=0,overlaps=0;
for(let j=0;j<tops.length;j++){
  const q=tops[j],L=lists[j],m=L.length,U=1<<m;
  const atoms=Array.from({length:q},(_,a)=>L.reduce((s,[r,k],i)=>s|((a%k===r)<<i),0));
  for(let I=1;I<U;I++){
    const cap=atoms.filter(a=>(a&I)===I).length;
    let mod=1;
    for(let i=0;i<m;i++)if(I>>i&1){
      const k=L[i][1];mod=mod/gcd(mod,k)*k;
    }
    if(cap!==0&&cap!==q/mod)throw Error('not one CRT class');
    crt++;
  }
  for(const a of atoms) for(let group=0;group<3**m;group++){
    const b=[0,0,0];let g=group;
    for(let i=0;i<m;i++){
      b[g%3]+=a>>i&1;g=Math.floor(g/3);
    }
    const D=b.filter(x=>x>0).length;if(!D)continue;
    const sum=b.reduce((s,c)=>s+c,0),base=6n;
    if(BigInt(D)*(base**BigInt(sum)-1n)>b.reduce((s,c)=>s+base**BigInt(D*c)-1n,0n)){
      throw Error('local overlap bound');
    }
    overlaps++;
  }
}
console.log({crt,overlaps});
```
