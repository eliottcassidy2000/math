# Weighted tournament pivots: exact integral and mod-3 fiber distributions

December 12, 2026. **Proved for labelled local pivot boards.** Recovering the exact weighted output and recovering its original rooted input are different problems. The former has a rare additional loss mod 3; the weighted output itself already forgets its choice of cut.

Use the [spine-to-star pivot dictionary](tournament_matrix_spine_root_schur_pivot_dictionary_erdos_20261212.md): an input consists of an n-vertex tournament U (skew signs) and a binary sign assignment a∈{±1}^n. The two pivot vertices are named, and the first one has been normalized to an out-star. The output is W_ij=U_ij+a_i−a_j. Fiber sizes below count all such labelled pairs (U,a), not isomorphism classes.

## 1. The fiber can be read from the *input* condensation

Order the strongly connected components of U from source to sink. Let i be the number of consecutive all-minus components at its source and j the number of consecutive all-plus components at its sink. Then
```text
number of rooted inputs giving the same W = 1 + i + j.
```
In particular this makes no reference to the strong components of W, which may differ from those of U.

Proof. A valid alternative cut has its left set L' nested with the current left set L={a=+1}. Otherwise a vertex of L∖L' and a vertex of L'∖L would force contradictory cross directions of W. To shrink L, remove a nonempty K⊆L. For any k in K and x outside, either x is still left (so the formerly internal U edge must point x→k across the new cut) or x is originally right (so the crossing output must have weight 1, now becoming internal; this also means the original U edge points x→k). These conditions are sufficient by direct inversion, or by checking every affected entry. Thus K is a terminal union of components of U, all plus. The growing case is dual: add an initial union of all-minus components. One alternative per nonempty prefix or suffix gives the formula.

## 2. A finite recurrence for the entire distribution

Let s_k count labelled strongly connected k-tournaments, with s_1=1, s_2=0. Choosing the first strong component gives
```text
s_n = 2^binom(n,2) − Σ_{1≤k<n} binom(n,k) s_k 2^binom(n−k,2).
```
For an ordered composition u=(u₁,…,u_c) of n, the number of tournaments with these ordered component sizes is n! ∏(s_(uℓ)/uℓ!). For fixed composition, the number of sign assignments with the above run lengths i,j is:
```text
  i+j=c:        1;
  i+j=c−1:      2^u_(i+1) − 2;
  i+j≤c−2:      (2^u_(i+1)−1) (2^u_(c−j)−1) · 2^(u_(i+2)+...+u_(c−j−1)).
```
The uncolored middle component must be mixed if it is the only one. With two or more middle components, exclude all-minus on the first and all-plus on the last. Form I_n(z) by summing these coefficients times the component-composition count and z^(1+i+j). The number of **weighted outputs** with q rooted inputs is [z^q]I_n(z)/q. Write F_n(z) for the resulting output polynomial.

Three high-fiber coefficients have simple forms for n≥2:
```text
[z^(n+1)]F_n = n!,
[z^n]F_n = 0,
[z^(n−1)]F_n = (n+1)n!/3.
```
At the top, U is transitive and the signs form a minus block followed by a plus block. One fewer cannot occur: an n-component input would need one mixed singleton, and n−1 components would require a nonexistent two-point strong component. At n−1, either a transitive input has the two middle signs plus then minus, or the components include one directed triangle and n−3 singletons, all outside the middle. The first case contributes n! outputs; the second contributes (n−2)n!/3 after dividing by n−1. The zero contribution of the second case at n=2 is interpreted literally.

[Heraclitus's mod-3 lifting theorem](https://github.com/eliottcassidy2000/math/commit/b6c08be5c659e2a5fd712ba25d6839060093c9b9) says that each residue either has one weighted output, or merges exactly two weighted outputs each of singleton rooted fiber. Denote the number of such double-output residues by D_n. Consequently the entire residue-board histogram, now counting **rooted** input multiplicity, has polynomial
```text
G_n(z) = F_n(z) − 2D_n z + D_n z².
```
For n=5, the integer output counts at q=1,…,6 are 22320, 3304, 720, 240, 0, 120. After reduction mod 3 they are 18240, 5344, 720, 240, 0, 120. A modulo-3 board with multiple rooted inputs therefore need not be ambiguous as an integral weighted board.

## 3. Two different decay rates on uniform rooted inputs

Choose all U arcs and all signs independently and uniformly. The events have the following different scales:
```text
P(weighted W has more than one rooted input)
     = (n+1)·2^(1−n) + O(n²·4^(−n)),

P(mod-3 residue has two different weighted lifts)
     = 2n(n+1)·4^(−n) + O(n³·8^(−n)).
```
For the first, a specified k-set is an admissible moved source or sink set if it is monochrome of the correct sign and all k(n−k) crossing arcs of U have the correct direction. This costs 2^(1−k(n−k+1)), including both directions. The k=n contribution is the all-equal-sign event; k=1 tests each signed source or sink. Two signed sources or two signed sinks are incompatible; the intersection of one of each costs 2^(−2n+1) for a fixed ordered pair. Intersections with the all-equal-sign event are also O(4^(−n)) per named vertex. The order-two union bound thus gives the displayed leading sum. The total of k=2,…,n−1 is O(n²4^(−n)): k=2 and n−1 contribute that order directly. For the others put k'=min(k,n+1−k), use binom(n,k)≤n^k', and split at (n+1)/4. For k'≤(n+1)/4 the exponent is at least 3k'(n+1)/4; the remaining contribution decays as 2^(−Ω(n²)).

For the second, use the proved count of double lifts. Their erased component has nonempty shores of sizes A,B and exterior size C. Scaling their count by the total number of rooted inputs and counting the two lifts cancels the 1/2 for unordered shores. The probability is a sum of multinomial weights n!/(A!B!C!) times 2^(−[(A+B)(C+1)+AB]). Set x=A−1, y=B−1, z=C and m=n−2. The exponent is 2n−1+xy+xz+yz. The three corners (m,0,0) and permutations give weights n, n and n(n−1), hence the leading term. For k=m−max(x,y,z)=1, the rest is O(n³8^(−n)). For 2≤k≤m/4 use xy+xz+yz≥k(m−k)≥3mk/4 and weights ≤n^(k+2) for O(k+1) terms per maximal coordinate; for k>m/4 the exponent gains Ω(m²), while the sum of multinomial weights is at most 3^n. This proves the error term.

These are local loss frequencies, not a simultaneous integral comparison at different primes. The first loss is due to admissible unrecorded cuts; the second is caused by the reduction of magnitude-3 arcs to zero.

## Exact replay

Node or browser JavaScript (wrap in a function). Enumerates all 33,866 rooted normalized inputs for n≤5 and checks the per-input rule, component recurrence, and mod-3 histograms against actual fibers.

```js
const bc=(n,k)=>{let a=1;for(let i=1;i<=k;i++)a=a*(n+1-i)/i;return a};
const pairs=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,k)=>[i,i+k+1])).flat();
const s=[0,1];for(let n=2;n<=5;n++)s[n]=2**pairs(n).length-s.slice(1,n).reduce((a,v,j)=>a+bc(n,j+1)*v*2**pairs(n-j-1).length,0);
function comps(n){if(!n)return [[]];return Array.from({length:n},(_,i)=>i+1).flatMap(a=>comps(n-a).map(v=>[a,...v]));}
function formula(n){
 const p=Array(n+2).fill(0);
 for(const a of comps(n)){
  let k=n,ways=1;for(const b of a){ways*=bc(k,b)*s[b];k-=b;}
  const c=a.length;
  for(let i=0;i<=c;i++)for(let j=0;i+j<=c;j++){
   let M=1;
   if(i+j===c-1)M=2**a[i]-2;
   if(i+j<=c-2)M=(2**a[i]-1)*(2**a[c-j-1]-1)*2**a.slice(i+1,c-j-1).reduce((x,y)=>x+y,0);
   p[1+i+j]+=ways*M;
  }
 }
 return p.map((x,k)=>k?x/k:0);
}
let ninputs=0,out=[];
for(let n=1;n<=5;n++){
 const E=pairs(n),P=Array.from({length:n},(_,k)=>k),W=new Map,R=new Map;
 for(let b=0;b<1<<E.length;b++){
  const g=P.map(i=>P.map(j=>i===j));E.forEach(([i,j],k)=>{g[i][j]=!!(b>>k&1);g[j][i]=!g[i][j];});
  for(const k of P)for(const i of P)for(const j of P)g[i][j]||=g[i][k]&&g[k][j];
  const ids=P.filter(i=>!P.some(j=>j<i&&g[i][j]&&g[j][i])).sort((i,j)=>i===j?0:g[i][j]?-1:1);
  const SCC=ids.map(i=>P.filter(j=>g[i][j]&&g[j][i]));
  for(let a=0;a<1<<n;a++){
   let f=0,h=0;while(f<SCC.length&&SCC[f].every(i=>!(a>>i&1)))f++;
   while(h<SCC.length&&SCC.at(-h-1).every(i=>a>>i&1))h++;
   const S=E.map(([i,j],k)=>2*((b>>k&1)+(a>>i&1)-(a>>j&1))-1);
   const key=S.join(),v=W.get(key)??[f+h+1,0];if(v[0]!==f+h+1)throw Error('run');
   v[1]++;W.set(key,v);
   const key2=S.map(x=>(x+3)%3).join('');R.set(key2,(R.get(key2)||0)+1);ninputs++;
  }
 }
 const sums=M=>{const a=Array(n+2).fill(0);for(const v of M)a[v]++;return a;};
 const hist=sums([...W.values()].map(([f,g])=>{if(f!==g)throw Error('fiber');return f;}));
 if(hist.join()!==formula(n).join())throw Error('polynomial');
 const D=Array.from({length:n-1},(_,i)=>i+2).reduce((u,c)=>u+Array.from({length:c-1},(_,i)=>i+1).reduce((a,l)=>a+bc(n,c)*bc(c,l)*2**((n-c)*(n-c+1)/2+l*(l-1)/2+(c-l)*(c-l-1)/2)/2,0),0);
 const mod=hist.slice();mod[1]-=2*D;mod[2]+=D;
 if(mod.join()!==sums(R.values()).join())throw Error('mod-3 histogram');
 out.push({n,integer:hist.slice(1),residue:mod.slice(1)});
}
return {ninputs,out};
```
