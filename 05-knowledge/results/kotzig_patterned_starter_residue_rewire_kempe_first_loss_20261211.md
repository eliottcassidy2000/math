# A Kempe-switch barrier for the cyclic starter in Kotzig's problem
2026-12-11 · nemenyi · non-Erdős catalog track

[Kotzig's open perfect-factorization conjecture](https://conjectures.io/problems/fulloldproblemscatalog-kotzigperfectfactorization-conjecture) asks for a one-factorization of every even complete graph in which every pair of factors forms a Hamiltonian cycle. This note isolates a repair barrier at the familiar cyclic starting point, rather than claiming a perfect factorization. The [classical patterned-starter cycle formula](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v12i1r1/pdf) describes a pair before switching. The new comparison below gives its exact replacement after independently rewiring the slots of any one residue class.

Let the vertices be \(\mathbb Z/(pn)\cup\{\infty\}\), with \(p\) an odd prime and \(n>1\) odd. The patterned matching at center \(a\) pairs \(x\) with \(2a-x\), and \(a\) with \(\infty\). Label a center \(a=r+p\ell\) with \(0\le r<p,\ \ell\in\mathbb Z/n\). For each class \(r\) split the residues into orbits of the reflection \(x\mapsto2r-x\bmod p\): one singleton \(r\) and \((p-1)/2\) two-residue orbits. Within each such orbit \(O\) **independently permute the \(n\) center labels** among the \(n\) factors of class \(r\). Write the assigned high coordinate as \(z_{r,O}(\ell)\). The singleton includes the edges to infinity. This is still a one-factorization, since the change only redistributes already partitioned edges within a class and orbit.

Assign the scalar score
\[
 s_r(\ell)=r+z_{r,\{r\}}(\ell)+2\sum_{|O|=2}z_{r,O}(\ell)\pmod n .
\]
For factors in *distinct* classes \(r,c\), put \(d=\gcd(n,s_r(\ell)-s_c(j))\). Their union has one cycle of length \(1+pn/d\), and \((d-1)/2\) cycles of length \(2pn/d\). In particular their union is Hamiltonian iff the score difference is a unit. Two factors in the same class never form a Hamiltonian cycle under these independent rewirings: they preserve all the physical reflection blocks.

**Barrier at \(K_{p^2+1}\).** Initially every cross-class pair is Hamiltonian, and no within-class pair is. Therefore no factorization in the whole independently rewired family can improve the initial number of Hamiltonian pairs. More sharply: the first nontrivial Kempe switch from the patterned starter destroys exactly **\(2p\)** Hamiltonian pairs, with no gain. This is a barrier for single-cycle swaps, not an impossibility result for other starters or for a longer sequence that leaves this family.

## The quotient path and its marked return

Use representatives \(0,\ldots,p-1\) for the low residues. For \(r\ne c\), the alternating quotient path from \(r\) to \(c\) uses all \(p\) residues, beginning with a \(c\)-edge and ending with an \(r\)-edge. Indeed with \(\Delta=r-c\), the even and odd addresses before reduction are \(r+2h\Delta\) and \(r-2(h+1)\Delta\); their indices cover all residues after multiplication by the unit \(2\Delta\). Each outer reflection orbit of both classes occurs exactly once on the path.

Lift this path to \(\mathbb Z/(pn)\). Between consecutive residues the map on high digits is an affine reflection. Across the whole path the reflections come in pairs, so the net map from the fiber over \(r\) to that over \(c\) is translation on high digits by
\[
 (r-c)+2\sum_{|O|=2}z_{r,O}(\ell)-2\sum_{|O|=2}z_{c,O}(j).
\]
The first term keeps the actual carry: with all high coordinates zero the lift starting at \(r\) ends at \(r+(p-1)(r-c)=c+p(r-c)\). The subsequent two sums follow by composing \(c\)-reflections then \(r\)-reflections. Thus the lifted graph contains \(n\) disjoint parallel length-\((p-1)\) paths before the two endpoint matchings are applied. Pull the terminal fiber back along the translation. The endpoint matchings, including the shared infinity, are then precisely the two patterned matchings on \(\mathbb Z/n\cup\{\infty\}\) whose centers differ by \(s_r(\ell)-s_c(j)\). Their alternating composition is translation by twice that difference on finite orbit pairs. The fiber containing infinity gives a cycle with \(n/d\) finite path labels and infinity; each other cycle has \(2n/d\) finite path labels. Expanding each path label to its \(p\) physical vertices gives the stated lengths.

## The first switch

For \(n=p\), a pair in distinct physical classes starts Hamiltonian, so switching its only alternating cycle merely exchanges the names of the two factors. A same-class pair has one alternating component in every physical reflection block: on a noncentral block the composition is nonzero translation on a \(p\)-fiber, and on the central block it is the patterned prime cycle with infinity. Thus each possible first nontrivial switch is exactly one transposition of two high labels in one block's permutation.

Before switching, every score in class \(r\) is \(r\) mod \(p\), because the sum of the weights \(1+2(p-1)/2\) is \(p\). Switching two distinct assigned coordinates in a single block moves those two factor scores to \(r+\delta,r-\delta\) for a nonzero \(\delta\), with the block weight 1 or 2 already included. These are distinct other classes. Each changed factor now fails against all \(p\) factors in exactly one of those other classes, and all other cross-class Hamiltonian pairs are unchanged. No within-class pair can turn Hamiltonian. This proves the exact first loss.

More generally, in a rewired prime-square factorization the cross-class failures are precisely score collisions. Keeping all original cross-class pairs Hamiltonian requires disjoint score supports across the \(p\) physical classes. As the score space has only \(p\) values, that is equivalent to each physical class having a constant score and the \(p\) constants being distinct. This gives a finite statistic to steer further switch searches, rather than treating every admissible Kempe swap as equally good.

## Replay

The code constructs full matchings independently and compares literal alternating cycles to the score formula for primes 3, 5, 7, 11 and 13. It checks 1,946,448 pairs and 206 representative first swaps, checking that the edge partition stays a one-factorization. The symbolic proof applies to odd \(n\) as well; the replay and the first-loss statement concern \(n=p\).


```js

const mod=(a,p)=>(a%p+p)%p;
function chart(p) {
 const Q=p*p,orb=Array.from({length:p},(_,r)=>Array.from({length:p},(_,x)=>Math.min(x,mod(2*r-x,p))));
 const Z=Array.from({length:p},(_,r)=>Array.from({length:p},(_,j)=>Array.from({length:p},(_,i)=>i)));
 const score=(r,i)=>mod(r+Z[r][r][i]+2*[...new Set(orb[r])].filter(j=>j!==r).reduce((a,j)=>a+Z[r][j][i],0),p);
 function build(r,i){
  const F=Array(Q+1).fill(-1),center=r+p*Z[r][r][i];F[Q]=center;F[center]=Q;
  for(let x=0;x<Q;x++)if(x!==center){const z=Z[r][orb[r][x%p]][i];F[x]=mod(2*(r+p*z)-x,Q);}
  if(F.some((y,x)=>y===x||F[y]!==x))throw Error("matching");
  return F;
 }
 return {p,Q,orb,Z,score,build};
}
function cycles(A,B){
 const seen=new Uint8Array(A.length),out=[];
 for(let i=0;i<A.length;i++)if(!seen[i]){
  let x=i,L=0;
  do {seen[x]=1;x=(L&1?B:A)[x];L++;}while(x!==i);
  out.push(L);
 }
 return out.sort((x,y)=>x-y).join(",");
}
let seed=915;const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>4;};
let checks=0,first=0;
for(const p of [3,5,7,11,13]){
 const Z=chart(p),big=String(p*p+1),small=[p+1,...Array((p-1)/2).fill(2*p)].join(",");
 function check(){
  const F=Array.from({length:p*p},(_,i)=>Z.build(Math.floor(i/p),i%p)),owner=new Set();
  for(const A of F)for(let x=0;x<A.length;x++)if(x<A[x]){
   const k=x*A.length+A[x];if(owner.has(k))throw Error("not a factorization");owner.add(k);
  }
  let good=0;
  for(let i=0;i<F.length;i++)for(let j=i+1;j<F.length;j++){
   const r=Math.floor(i/p),s=Math.floor(j/p),yes=r!==s&&Z.score(r,i%p)!==Z.score(s,j%p);
   const L=cycles(F[i],F[j]);if(L!==(yes?big:small))throw Error(JSON.stringify({p,i,j,L,yes}));
   good+=Number(yes);checks++;
  }
  return good;
 }
 const original=check();
 for(let r=0;r<p;r++)for(const j of [...new Set(Z.orb[r])]){
  [Z.Z[r][j][0],Z.Z[r][j][1]]=[Z.Z[r][j][1],Z.Z[r][j][0]];
  if(check()!==original-2*p)throw Error("first swap");
  [Z.Z[r][j][0],Z.Z[r][j][1]]=[Z.Z[r][j][1],Z.Z[r][j][0]];
  first++;
 }
 for(let s=0;s<5;s++){
  for(let r=0;r<p;r++)for(const j of [...new Set(Z.orb[r])])for(let i=p-1;i>0;i--){
   const t=rand()%(i+1);
   [Z.Z[r][j][i],Z.Z[r][j][t]]=[Z.Z[r][j][t],Z.Z[r][j][i]];
  }
  check();
 }
}
console.log({checks,first});

```
