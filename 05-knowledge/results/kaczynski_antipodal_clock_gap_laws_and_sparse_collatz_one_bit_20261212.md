# Local defects of antipodal clocks and sparse Collatz carries

Two ways a long pattern can hide a small discrepancy are now exactly enumerable. In [Euler's optimal tetrahedral clocks](euler_fixed_tetrahedral_clocks_antipodal_transversals_20261212.md), a long period can have only two non-30 gaps. In [Gauss's sparse-zero Collatz fibers](gauss_collatz_sparse_zero_all_order_fiber_polynomials_20261212.md), the dominant collision family always differs in one source bit, even after a common suffix. Both admit an exact finite counting register.

## One odd transition mask gives the entire clock-gap histogram

On the 15-grid divide all start positions by 15. Normalize the clock to contain zero, and write its indicator \(a_i\) in the cyclic \(2d\)-grid. The antipodal condition is \(a_{i+d}=1-a_i\) and \(a_0=1\). Put \(t_i=a_i\oplus a_{i+1}\) for \(0\le i<d\), using \(a_d=0\). Then the uniform clock corresponds bijectively to **a uniform odd-weight mask** t on the d-cycle. Its number of transitions k is odd. Let \(u_1,\ldots,u_k\) be the positive cyclic spacings of its support, with sum d.

The clock's gap multiset, in units of 15, consists of \(d-k\) copies of 1 and the k numbers \(1+u_1,\ldots,1+u_k\). Indeed t repeats in the other half but a is complemented there: the two copies of each spacing are a one-run and a zero-run, and each zero-run yields one nonunit gap of that length plus one. All other gaps are unit.

For a specified spacing histogram \(m_\ell\) with \(\sum m_\ell=k,\ \sum\ell m_\ell=d\), the exact number of normalized clocks is
\[
 d\,\frac{(k-1)!}{\prod_\ell m_\ell!}.
\]
Mark one of the k transitions, choose its one of d positions and the ordered composition of d with that histogram, then forget the marked transition. When d is a power of two the odd-weight mask is primitive and translations of the physical clock reduce to rotations of t: for each residue shift mod d exactly one of the two lifts gives \(a_0=1\). Thus the number **up to translation** is precisely \((k-1)!/\prod m_\ell!\) in that case. Conditional on k, the spacing sequence with a uniform marked transition is a uniform positive composition.

## Exact and typical numbers of exceptional gaps

For even d put \(Z=d-k\), the odd number of zero sites in t, and let R be the number of zero runs of t. If E is the number of gaps different from 30, then \(E=Z+R\): there are Z unit gaps and the nonunit gaps unequal to 2 occur exactly at spacings larger than one. The number of normalized clocks with \(Z=z,R=r\) is
\[
 \frac{d}{r}\binom{z-1}{r-1}\binom{d-z-1}{r-1},
 \qquad z\text{ odd},\quad 1\le r\le\min(z,d-z).
\]
Choose the r positive zero-run lengths and r positive one-run lengths, and count possible positions of a marked zero-run start. Thus there are precisely d normalized clocks with two exceptional gaps, or **one** up to translation when d is dyadic. Three exceptional gaps are impossible, and there are d normalized clocks with four when d≥4. For any fixed admissible E the formula is polynomial in d at large even d; its leading degree is the largest r with \(z+r=E,\ z\) odd and \(z\ge r\).

Equivalently \(E=d-\sum_i t_i t_{i+1}\) with cyclic indexing. For d≥6 the exact mean and variance are \(3d/4\) and \(5d/16\), since the odd-parity constraint leaves any four coordinates independent. Adjacent products have variance \(3/16\) and covariance \(1/16\) exactly for neighbors, zero for disjoint pairs. The normalized E tends to a standard normal. One elementary proof is to couple to independent fair bits by fixing the last bit to force odd parity (changes the sum by at most two), then block the remaining 1-dependent sum into independent groups of length tending to infinity but \(o(\sqrt d)\), removing one separating term at each join; the centered removed terms have \(o(d)\) variance and the independent blocks obey Lindeberg's condition.

For \(d=2^s\) the longest physical gap \(G_{\max}\) also has the following exact limiting lattice scale:
\[
 \lim_{s\to\infty}\Pr(G_{\max}\le15(s+c+1))=\exp(-2^{-c-1})
 \quad(c\in\mathbb Z\text{ fixed}).
\]
In units of 15 a longest gap is 2 plus the longest zero run in t. Count starts of a run of at least \(m=s+c\) zeros by the pattern \(1\,0^m\) on the circle. Two starts within distance m cannot both occur; separated k-tuples specify disjoint bits, so for fixed k the joint probability is \(2^{-k(m+1)}\) even under odd parity. There are \(d^k(1+O_k(m/d))\) such ordered separated k-tuples. Thus factorial moments converge to those of Poisson mean \(d2^{-m-1}=2^{-c-1}\), and the zero-count probability gives the formula. No raw tournament sampling model is assumed; this is the uniform fixed-tag clock ensemble.

## The leading sparse Collatz collision is exactly one low bit

Fix the zero budget \(b\ge2\) and take a odd steps. In Gauss's leading family, write \(q=2/3\) and let \(\ell\ge2\) be the mixed level. The shared \(b-2\) zeros are at distinct higher levels. In increasing zero index the two lowest weights are one and two. One prefix puts both at \(\ell\), so their normalized contribution is \(3q^\ell=2q^{\ell-1}\). The other places one at level zero and one at \(\ell-1\), so it contributes \(1+2q^{\ell-1}\). Accordingly its source is **exactly one smaller** for every common suffix, by the affine inverse-source formula (the normalized offset is subtracted). Its prefix begins with a zero step, so the smaller integer source is even. Adding one changes **only bit zero**, independently of every subsequent tape choice. This includes 2-adic sources with their natural residue bits.

Gauss's theorem counts exactly \(\binom{a-1}{b-1}\) such pairs, with only \(O_b(a^{b-2})\) other pairs. Therefore a uniformly sampled collided prefix, at fixed b and growing a, belongs with probability \(1-O_b(1/a)\) to a two-element class whose inverse sources differ only at bit zero. The fraction of all prefixes with any other same-carry prefix is \(2b/a+O_b(a^{-2})\), by dividing twice the leading count by \(\binom{a+b}{b}\) and using the lower-order larger classes.

In a uniformly sampled leading pair, the mixed level \(\ell\) is the minimum of a uniformly chosen \((b-1)\)-subset of \(\{2,\ldots,a\}\). Its exact mass is \(\binom{a-\ell}{b-2}/\binom{a-1}{b-1}\). Hence the mark \(\ell/a\) tends to \({\rm Beta}(1,b-1)\), although the affected source bit never moves. This is a conditional cancellation law for the sparse inverse register, not a stopping-time or convergence argument for Collatz.

## Literal replay

The code checks the clock bijection, its histogram counts and its defect counts on 43,690 actual transversals, and the common-suffix residue difference on 6,460 leading sparse Collatz pairs.

```js
const C=(n,k)=>{if(k<0||k>n)return 0n;let b=1n;for(let j=1;j<=k;j++)b=b*BigInt(n-j+1)/BigInt(j);return b;};
const fact=n=>{let a=1n;for(let i=2;i<=n;i++)a*=BigInt(i);return a;};
const count=V=>{const c=new Map();for(const a of V)c.set(a,(c.get(a)||0)+1);return c;};
const ord=V=>V.slice().sort((a,b)=>a-b);
let total=0;
for(let d=2;d<=16;d+=2){
 const H=new Map(),E=new Map();
 for(let z=0;z<1<<(d-1);z++){
  const a=[1,...Array.from({length:d-1},(_,i)=>(z>>i)&1)];a.push(...a.map(x=>1-x));
  const P=a.map((v,i)=>v?i:-1).filter(i=>i>=0);
  const G=P.map((p,i)=>(P[(i+1)%d]-p+2*d)%(2*d));
  const T=a.slice(0,d).map((v,i)=>v!==a[i+1]?i:-1).filter(i=>i>=0), k=T.length;
  const U=T.map((p,i)=>k===1?d:(T[(i+1)%k]-p+d)%d);
  if(k%2===0||ord(G).join()!==[...Array(d-k).fill(1),...ord(U).map(x=>x+1)].join())throw Error("coupling");
  const g=ord(U).join();H.set(g,(H.get(g)??0n)+1n);
  const z0=d-k,e=G.filter(x=>x!==2).length,r=e-z0,key=[z0,r].join();E.set(key,(E.get(key)??0n)+1n);
  total++;
 }
 for(const [u,v] of H){const a=u.split(",").map(Number),M=count(a),den=[...M.values()].reduce((p,m)=>p*fact(m),1n);if(v*den!==BigInt(d)*fact(a.length-1))throw Error([d,u]);}
 for(const [p,v] of E){const [z0,r]=p.split(",").map(Number);if(v*BigInt(r)!==BigInt(d)*C(z0-1,r-1)*C(d-z0-1,r-1))throw Error([d,p]);}
}
let cp=0;
for(let a=3;a<=14;a++)for(let b=2;b<=Math.min(6,a);b++){
 const D=a+b, M=3n**BigInt(a),mod=1n<<BigInt(D);
 const pow=x=>2n**BigInt(x)*3n**BigInt(a-x);
 const inv=Array.from({length:1},()=>{let u=1n;for(let z=0;z<10;z++)u=(u*(2n-M*u))&(mod-1n);return u})[0];
 function check(H,l){
  const shared=H.reduce((s,x,i)=>s+(2n**BigInt(i+2))*pow(x),0n);
  const A=shared+3n*pow(l),B=shared+M+2n*pow(l-1);
  if(B-A!==M)throw Error("carry");
  const x=(-B*inv-1n)&(mod-1n),y=(-A*inv-1n)&(mod-1n);
  if((x^y)!==1n||x%2n!==0n)throw Error("flip");
  cp++;
 }
 function go(q,L){if(L.length===b-1){check(L.slice(1),L[0]);return;}for(let i=q;i<=a;i++)go(i+1,[...L,i]);}
 go(2,[]);
}
console.log({clocks:total,leadingCollatzPairs:cp});

```
