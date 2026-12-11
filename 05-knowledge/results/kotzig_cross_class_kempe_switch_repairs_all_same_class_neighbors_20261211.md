# A cross-class Kempe switch repairs every same-class neighbor
2026-12-11 · nemenyi · Kotzig perfect factorization

The [residue-score theorem](https://github.com/eliottcassidy2000/math/blob/67edc72fafee535bec7f6ef823d8a99f56050df5/05-knowledge/results/kotzig_patterned_starter_residue_rewire_kempe_first_loss_20261211.md) describes the first obstruction in the cyclic starter on \(K_{p^2+1}\): any nontrivial first switch loses exactly \(2p\) Hamiltonian pairs and creates cross-class pairs with equal scores. These collisions also create the **first way to leave** the independently rewired family. The effect inside the physical residue classes is exact even though the effect on other cross-class pairs can vary.

**Theorem.** Let \(p\ge3\) be prime. Take any one-factorization in the independently residue-rewired family of the preceding note. Let \(A,B\) have different physical residue classes \(r,c\), but the same virtual score, so their union is not Hamiltonian. Switch the two matching colors on **any one** alternating component of \(A\cup B\), obtaining \(A',B'\). Then \(A'\) is a perfect partner to every other factor in class \(r\), and \(B'\) is a perfect partner to every other factor in class \(c\). Thus this switch creates exactly \(2(p-1)\) Hamiltonian pairs *within* the original classes. The pair \(A',B'\) remains non-Hamiltonian because its union has not changed.

This is a repair mechanism inside a still-open [Kotzig](https://conjectures.io/problems/fulloldproblemscatalog-kotzigperfectfactorization-conjecture) search, not a net-gain claim or an existence claim for perfect factorizations.

## The two possible types of switch

The common alternating quotient path runs through the \(p\) low residue fibers, from \(r\) to \(c\). Its \(p\) lifted copies will be called strands, each with one point per fiber. Since the virtual scores agree, pulling the endpoint matchings to the same labels makes their centers coincide. Thus the \(A,B\) component through infinity uses exactly the central strand and the two edges to infinity. Every other component uses two paired strands, joined at both ends by the two endpoint matching edges. A component of either type contains every connection along its one or two strands.

Now fix any unchanged factor \(F\) in class \(r\) other than \(A\). Before switching, \(A\cup F\) has exactly one alternating cycle in each physical \(r\)-reflection block. In a two-residue block, both matchings link its two fibers, all \(p\) points on a side are covered, and the high-coordinate parameters of the two matchings differ because the assignments in that block were a permutation. The alternating composition is a nonzero translation on the prime field. In the central block (the \(r\)-fiber plus infinity), the two distinct centers give the prime patterned Hamiltonian cycle. These are all the vertices.

* If the switched component contains infinity, one \(A\)-edge is removed from each outer block's alternating cycle, and one is removed from the central cycle (its edge between infinity and the central strand). Each opened cycle becomes a path spanning its block. The \(B\)-edges acquired by \(A'\) join these paths in the order of the quotient path. The acquired edge to infinity closes the same spanning path into one Hamiltonian cycle.
* If the switched component uses two strands, remove two \(A\)-edges from every outer block. Its alternating cycle opens into two spanning paths. Each path starts and ends with an \(F\)-edge and alternates, hence has odd length; its endpoints lie on opposite sides of the two-residue block. This transports the two strands by a permutation of them. At the central \(r\)-block there is only one removed edge: it joined the two selected strand endpoints. Removing it gives one spanning path joining those ends. The acquired \(B\)-edges connect the two rails along the quotient path and join their terminal ends in the last fiber. Regardless of the intervening strand permutations, the two rails joined at both ends form one cycle. All opened paths are included, so it is Hamiltonian.

Thus \(A'\cup F\) is Hamiltonian for every indicated \(F\). Reverse the quotient-path direction for the symmetric statement about \(B'\). No other within-class pair changes. Cross-class losses are not part of the theorem; even for small primes the net change over all classes can be negative.

## Replay

The code constructs literal rewired factors for four primes and switches each actual colliding cross-class cycle, including both kinds of strand. It checks 337,032 repaired within-class pairs over 3,372 central and 14,875 paired-strand switches. The randomized rewirings are finite checks, not the proof.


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

function makeCycles(A,B){
 const seen=new Uint8Array(A.length),out=[];
 for(let x=0;x<A.length;x++)if(!seen[x]){
  let y=x,l=0,C=[];
  do {seen[y]=1;C.push(y);y=(l++&1?B:A)[y];}while(y!==x);
  out.push(C);
 }
 return out;
}
function hamilton(A,B){
 let x=0,j=0;do {x=(j++&1?B:A)[x];}while(x!==0);
 return j===A.length;
}

let seed=915;const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>4;};
let tests=0,center=0,outer=0,instances=0;
for(const p of [3,5,7,11]){
 for(let round=0;round<5;round++){
  const D=chart(p),{Z}=D,m=p*p;
  if(!round){[Z[0][0][0],Z[0][0][1]]=[Z[0][0][1],Z[0][0][0]];}
  else for(let r=0;r<p;r++)for(const i of new Set(D.orb[r]))for(let j=p-1;j>0;j--){
   const z=rand()%(j+1);[Z[r][i][z],Z[r][i][j]]=[Z[r][i][j],Z[r][i][z]];
  }
  const F=Array.from({length:m},(_,i)=>D.build(Math.floor(i/p),i%p));
  for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
   const a=Math.floor(i/p),b=Math.floor(j/p);
   if(a===b||D.score(a,i%p)!==D.score(b,j%p))continue;
   const A=F[i],B=F[j];instances++;
   for(const U of makeCycles(A,B)){
    const A1=A.slice(),B1=B.slice();
    for(const x of U){A1[x]=B[x];B1[x]=A[x];}
    U.includes(m)?center++:outer++;
    for(let k=0;k<p;k++){
     if(a*p+k!==i){if(!hamilton(A1,F[a*p+k]))throw Error("A1");tests++;}
     if(b*p+k!==j){if(!hamilton(B1,F[b*p+k]))throw Error("B1");tests++;}
    }
   }
  }
 }
}
console.log({tests,center,outer,instances});

```
