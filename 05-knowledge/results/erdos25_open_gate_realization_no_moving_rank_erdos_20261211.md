# Erdős #25: open gate realization without a small moving prime core

**PROVED.** Every nonempty open residue target on a suitably sparse infinite set of prime coordinates can be realized, up to Haar null sets, by activated singleton rules of pairwise incomparable squarefree moduli. The rules have natural density equal to the target's Haar measure for **every** choice of fine residues consistent with their coarse gates. Their reciprocal sum diverges and no bounded residual rank can be obtained using a subpower moving core, even after deleting a family of finite reciprocal mass. This separates two sufficient strategies in [Erdős #25](https://www.erdosproblems.com/25); it is not a statement about all rule families.

## 1. The target and the claimed rank obstruction

Fix any infinite set \(\mathcal P\) of primes with \(\sum_{p\in\mathcal P}1/p<\infty\), and a nonempty open set \(U\subset G=\prod_{p\in\mathcal P}\mathbf Z/p\), with normalized product measure. Lift \(U\) to the full profinite integers. There is a family of distinct moduli \(m\) with a specified coarse tag \(n\equiv a_m\bmod d_m\), \(d_m\mid m\), such that for **any** normalized singleton residues \(r_m\equiv a_m\bmod d_m\), the union of the rules \(n\equiv r_m\bmod m,\ n\ge m\) has natural density \(\mu(U)\). The Haar limsup of the full congruence cylinders is \(U\) modulo null sets. Every \(m\) is squarefree, no two are comparable by divisibility, and \(\sum_m1/m=\infty\).

In fact, let any finite-reciprocal-mass subfamily be deleted, fix any \(k\), and suppose \(D(X)\) is an integer such that every retained \(m\le X\) has at most \(k\) prime factors not dividing \(D(X)\). Then
\[
 \limsup_{X\to\infty}\frac{\log D(X)}{\log X}\ \ge\ 1 .
\]
In particular this cannot be deduced by trimming a summable family and applying the [subpower moving-rank criterion](https://github.com/eliottcassidy2000/math/commit/3f02e668edbe70e87b6c9a8176af26374931112b). This does not claim separation from every method using larger activated coarse faces. It uses those faces deliberately.

## 2. A same-scale bank has a uniform positive hit probability

By [Mertens's reciprocal-prime theorem](https://portal.mardi4nfdi.de/wiki/A_contribution_to_analytic_number_theory._On_the_distribution_of_primes.), the primes outside \(\mathcal P\) in \([Y,Y^2]\) have reciprocal sum tending to \(\log 2\) as \(Y\to\infty\); the deleted \(\mathcal P\)-tail tends to zero. For fixed \(j\ge2\) and sufficiently large \(Y\), let \(B\) be that bank, \(b_p=1/p\) and \(1/2\le\lambda=\sum_B b_p\le1\), with \((j-1)/Y\le1/4\). For each \(j\)-subset \(S\) of \(B\), take one rule modulo \(q_S=\prod_{p\in S}p\), with completely arbitrary residues, varying by \(S\). Their reciprocals sum to
\[
 \mathbb E Z=e_j(b)\ge \frac{(1/4)^j}{j!}=:c_j>0,
\]
where \(Z\) is the number of bank rules matched by a Haar address. This lower bound follows by choosing distinct indices in order, with remaining weight at least \(\lambda-(j-1)/Y\).

For any pair \(S,T\), the match probability is either zero (incompatible residues on the overlap) or \(\prod_{p\in S\cup T} b_p\), so the coherent choice of residues dominates every second moment. A union of size \(h\) has at most \(3^h\) ordered decompositions into the two subsets (members in only \(S\), only \(T\), or both). Consequently
\[
 \mathbb E Z^2\le\sum_{h=j}^{2j}3^h e_h(b)\le e^3,\qquad
 \Pr(Z>0)\ge c_j^2 e^{-3}.
\]
This is uniform over all assignments of the fine residues. The bank has support of rank \(j\) not because of a fixed small core, but because each of its constituent primes contributes a comparable amount to \(\log q_S\).

## 3. Build the rules and prove the density

Enumerate \(\mathcal P\) and decompose \(U\) into disjoint prefix cylinders \(C_u=[a_u]_{d_u}\), \(0\le a_u<d_u\), taking the first prefix that forces membership. The moduli \(d_u\) are squarefree and \(\sum_u1/d_u=\mu(U)\). For the whole space one can use the single cylinder of modulus one. Use stages \(j=2,3,\ldots\) visiting each cylinder infinitely often. At stage \(j\) for \(C_u\), choose finitely many mutually disjoint banks as above, outside every earlier bank; take all moduli \(m=d_u q_S\) from every bank, and prescribe just \(a_u\bmod d_u\). Choose each \(Y>d_u\) and so large that all new moduli are larger than those from earlier banks. No private bank prime belongs to \(\mathcal P\).

Each bank supplies reciprocal mass at least \(c_j/d_u\) among the actual moduli. Conditional on \(C_u\) it succeeds with probability at least \(c_j^2 e^{-3}\), and different banks use disjoint prime coordinates. Thus finitely many banks at the stage suffice both to give reciprocal mass at least one and to make the conditional probability of at least one matched rule at least \(1/2\). Choose the number using those bounds, so the assertion holds simultaneously for every allowed residue assignment. Within a bank two \(j\)-element supports of equal cardinality cannot contain one another. Across banks each modulus has private prime factors not used in the other bank or in any coarse tag. This proves the antichain assertion and divergence.

Every actual hit of a fine rule in \(C_u\) is already past \(d_u\), because it is past its own \(m\ge d_u\). In the first \(X\) integers the activated coarse tag contains at most \(\lfloor X/d_u\rfloor\) values: \(n=a_u+d_u t\) with \(t\ge1\). Accordingly the full count is at most \(X\mu(U)\) for every \(X\), with no sum of period errors. For a fixed \(C_u\), its infinitely many stages are independent conditional on the gate, each with probability at least \(1/2\). Almost every address inside it therefore matches infinitely many full fine rules. All rules lie in \(U\), proving the Haar limsup assertion. Finite subunions of the full fine rules have periodic densities approaching \(\mu(U)\). Activation changes each such finite union only in a finite initial segment, supplying the matching lower natural density.

After any deletion of finite reciprocal mass, infinitely many stages still have a retained modulus, since every stage carried at least one reciprocal unit. At its own cutoff \(X=m\) the common core must contain \(j-k\) bank primes, each at least \(Y\), whereas
\[
 \log X\le \log d_u+2j\log Y\le (2j+1)\log Y .
\]
Therefore \(\log D(X)/\log X\ge(j-k)/(2j+1)\) along arbitrarily large \(j\), giving a robust obstruction with wide banks. For the stated lower bound 1, make the stage-\(j\) banks narrower: \([Y,Y^{1+1/j}]\) instead of \([Y,Y^2]\). With \(j\) fixed while choosing \(Y\), Mertens gives limiting bank load \(\log(1+1/j)>0\). Replace \(c_j\) by \((\log(1+1/j)/4)^j/j!\) after taking \(Y\) so large that at least half of that limiting load remains and \((j-1)/Y\le\log(1+1/j)/4\). The proof and choice of sufficiently many banks are unchanged. The logarithmic denominator is now \((j+2)\log Y\), and \((j-k)/(j+2)\to1\).

For a concrete variety of targets, the mixed-radix map on \(G\) with the primes of \(\mathcal P\) as radices is continuous and Haar-uniform on \([0,1]\): a finite prefix gives its interval of length \(1/d_u\). Thus every positive density at most one occurs. For \(0<\alpha<1\) one can even take a dense open target with measure \(\alpha\). First choose a tiny cylinder inside each element of a countable basis, with total mass \(<\alpha\). Add an open sublevel of the mixed-radix map until reaching \(\alpha\), using continuity of the added mass. The resulting boundary has measure \(1-\alpha\), so the example is not relying on a zero-measure profinite boundary. It is a realization theorem with a designed coarse envelope, not a general way of finding such an envelope in a given system.

## Exact replay

The script tests arbitrary fine residue choices on four finite banks, enumerates their complete periods, checks the actual compatible-pair second moments against the coherent upper bound, and verifies the activated coarse upper count after applying a common CRT tag. It checks 1,240 assignments, 570,900 period visits and 6,200 activation prefixes. The infinite construction uses the uniform moment bounds rather than these finite examples.

```js
const check=x=>{if(!x)throw Error("replay mismatch");};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const bc=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
function* sets(n,r){for(let k=0;k<1<<n;k++)if(bc(k)===r)yield k;}
const rng=(()=>{let z=31;return n=>{z=(Math.imul(z,1664525)+1013904223)>>>0;return (z>>>12)%n;};})();
let patterns=0,periodVisits=0,activation=0;
for(const [P,j,rounds,d,t] of [
 [[2,3,5],2,900,7,2],[[2,3,5,7,11],3,180,13,4],[[3,5,7,11],2,100,2,1],[[2,3,5,7],4,60,11,0]
]){
 const qs=[...sets(P.length,j)].map(s=>P.reduce((h,p,i)=>s>>i&1?h*p:h,1));
 const Q=P.reduce((s,p)=>s*p,1), Q0=BigInt(Q);
 const mean=qs.reduce((s,q)=>s+BigInt(Q/q),0n);
 const same=qs.reduce((s,q)=>s+qs.reduce((r,p)=>r+BigInt(Q*gcd(q,p)/(q*p)),0n),0n);
 for(let v=0;v<rounds;v++){
  const labels=qs.map(q=>rng(q));
  if(Q===30){let k=v;for(let i=0;i<qs.length;i++){labels[i]=k%qs[i];k=Math.floor(k/qs[i]);}}
  let E=0n,M=0n,S=0n;
  for(let x=0;x<Q;x++){
   let c=0;for(let j=0;j<qs.length;j++)if(x%qs[j]===labels[j])c++;
   E+=BigInt(c);M+=BigInt(c*c);if(c)S++;periodVisits++;
  }
  let predicted=0n;for(let i=0;i<qs.length;i++)for(let j=0;j<qs.length;j++){
   const g=gcd(qs[i],qs[j]);if((labels[i]-labels[j])%g===0)predicted+=BigInt(Q*g/(qs[i]*qs[j]));
  }
  check(E===mean&&M===predicted&&M<=same&&S*same>=mean*mean);
  const n0=labels.map((r,i)=>{for(let k=0;;k++){const x=t+d*k;if(x%qs[i]===r)return x;}});
  for(const h of [1,19,97,251,999]){
   const u=new Set;
   for(let i=0;i<qs.length;i++)for(let x=n0[i]+d*qs[i];x<=h;x+=d*qs[i])u.add(x);
   check(u.size*d<=h&&[...u].every(x=>x>=d&&x%d===t));activation++;
  }
  patterns++;
 }
}
console.log({patterns,periodVisits,activation});
```
