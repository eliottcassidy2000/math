# Pairwise designs reach the noisy quartet degree bound at fixed odd distances

For m nonroot labels the comparison positions are the edges of K_m. A legal rooted quartet probe is the XOR of two incident edges of K_m. Thus a bank is a simple subgraph F of L(K_m). Its reports give Hamming distance |delta_F(S)| for two comparison assignments whose disagreement set is S. We allow common reversal. In the order promise one can realize any singleton S by adjacent transposition, so degree >=d at every comparison position is still necessary. The lower bound is ceil(d binom(m,2)/2), as in [Euclid's all-even and high-odd theorem](https://github.com/eliottcassidy2000/math/commit/a9c7276dfc87344a4029887e1eb290fb372ab28b).

**New theorem.** For every fixed odd d>=3, this bound is attained for all sufficiently large m, with no residue restriction. The first construction below treats m congruent to 1 mod 4; the parity-repair section removes this restriction. The construction protects arbitrary binary comparison assignments up to common reversal, not merely orders. On m=q^j labels, for any odd prime power q and j>=2 with q^j congruent to 1 mod 4, it works simultaneously at all odd distances 3<=d<=2q-3. For example the 121-label board has exact degree-bound banks at every odd distance from 3 through 19. This is a different objective from the 5896-probe affine relay at distance 1.

## A splitting lemma

Use a pairwise balanced design: each pair of labels is in exactly one block. All block sizes v are odd. Put k_min=min binom(v,2), k_max=max binom(v,2). Assume
```
m = 1 mod 4,  (m-1)/2 >= k_min,  k_max < 2 k_min,
3 <= d <= min(2v-3),  d odd.
```
Within each block orient the label pairs cyclically as a regular tournament, solely to choose one endpoint of each pair. A comparison is assigned to its tail. The auxiliary incidence multigraph has a label vertex and a block vertex for each label and block, with one socket edge from the block to the chosen label for each comparison. Every label receives sum_(blocks through label) (v-1)/2 = (m-1)/2 sockets, an even number. Every block has binom(v,2) sockets.

The auxiliary graph is k_min-edge-connected. If the label sides of a cut are A and B, a block containing a labels of A and b of B contributes at least min(a,b)(v-1)/2 >= ab/2. Summing ab over the blocks gives |A||B| because pairs do not repeat. Thus any cut with both label sides nonempty costs at least (m-1)/2. If all labels are on one side, separating a block costs at least k_min.

Now apply [Mader's edge-connectivity splitting-off theorem](https://www.sciencedirect.com/science/article/pii/S0167506008705041) at the label vertices. The complete splitting form used here pairs all incident edges at an even-degree vertex with no incident bridge, preserving pairwise edge connectivity among all remaining vertices. Each label can be eliminated in turn: connectivity among surviving vertices never drops below k_min, and splitting at one label adds only block-to-block edges, so remaining labels keep their even degrees. Each pair of sockets becomes a physical comparison-pair probe, since the two comparisons share the eliminated label. The split quotient Q has degree binom(v,2) at its block and edge connectivity >=k_min. Loops cannot actually occur for equal block sizes. For mixed sizes, loops can occur; they are still legal at the comparison level, unless they duplicate an internal probe. This is addressed below.

### Avoiding same-block socket pairs in the mixed case

The connectivity proof alone would not prohibit a loop at a larger block. Remove all quotient loops by a local exchange that does not decrease any cut on the block vertices. At a label with a pair both from block A, choose a matched pair at that same label neither of whose sockets is from A. Such a pair exists: if A supplies t=(v-1)/2 sockets and the label has total R=(m-1)/2, then R>2t when m>=2v, and every non-A socket cannot be matched to A. In fact the presence of an A-A pair makes the same argument valid already at R=2t. Replace A-A and U-V by A-U and A-V. The number of cut edges never decreases: the old U-V crossing, if present, is replaced by exactly one crossing, and if U,V are on the same side opposite A there are two new crossings. Both new pairs join different blocks, even if U=V. This strictly decreases the total number of loops. Our assumptions imply R>=k_min; in the two uses below m>=2 max(v), so R>2t can equivalently be checked as m>2v-1. Add this mild size condition in the mixed-block lemma if not already guaranteed. Repeat to eliminate all loops. Probes are now a genuine matching between distinct blocks at the comparison level; parallel quotient edges are fine.

Since k_max<2 k_min, deleting one vertex of Q leaves a connected graph: otherwise at least two components each send k_min edges to the deleted vertex. Also k_min>=d (binom(v,2)>=2v-3 for v>=3).

## Assemble the bank

Inside each block use (d-1)/2 edge-disjoint Hamilton cycles in L(K_v). They exist by the [Bryant–Herke–Maenhaut–Smith line-graph theorem](https://arxiv.org/abs/2012.00988), because K_v for odd v is even-regular Hamiltonian. Add the physical socket matching; it is disjoint from all probes internal to blocks. Every comparison now has degree d. To see the distance, distinguish three cases:

1. If a cut splits no block, it crosses at least k_min matching edges by Q.
2. If it splits two or more blocks, the internal cycles contribute at least 2(d-1)>=d.
3. If it splits exactly one block, that block contributes at least d-1 internally. If no matching edge crosses, all other blocks must have the same sign (Q minus the split block is connected). Each comparison of the split block has a matching partner outside it, so would have to have that same sign. Contradiction.

Hence the graph is d-edge-connected with exactly d binom(m,2)/2 probes. The local circles alone would not have sufficed: the integral pairing at labels is what prevents one partially flipped module from slipping through.

## Two families of designs

* Affine lines of F_q^j partition the pairs into q-point blocks. Here k_min=k_max=binom(q,2), and (m-1)/2>=k_min already for m>=q^2. No loops are possible in Q. This yields the explicit affine family.
* For any fixed odd d>=3, choose an odd q>=7, q not congruent to 1 mod 3, with d<=2q-3 (q need not be a prime power). Use the size set {q,q+2}. For Wilson's pairwise balanced design [existence theorem](https://doi.org/10.1016/0097-3165(75)90067-9), the two required gcds are gcd(q-1,q+1)=2 and gcd(q(q-1),(q+2)(q+1))=2. Thus for all sufficiently large m congruent to 1 mod 4 the design exists, and k_max<2 k_min. This finishes the first, residue-restricted construction.

## Removing the residue condition: every sufficiently large order

**Stronger theorem:** For each fixed odd d>=3, the lower bound is attained for *every* sufficiently large m, not just m=1 mod 4. There is exactly one extra matching socket when binom(m,2) is odd.

Choose an odd q>=11 not congruent to 1 mod 3, large enough for d<=2q-3, and apply Wilson to block sizes {q,q+1,q+2}. The size-minus-one gcd is 1 and the v(v-1) gcd is 2, so both admissibility conditions are automatic. For large m this supplies the design. Orient each block nearly regularly: use a regular tournament for odd size, and delete one vertex from a regular tournament on v+1 vertices for even size. Initially each label in a block of size v has at least floor((v-1)/2) sockets there, based on tails.

The global sum of socket counts is N=binom(m,2). Set the desired parity vector to all even when N is even; when N is odd set just one fixed label odd. The actual parity vector differs on an even number of labels, so a subset of edges of a Hamilton path on the labels has exactly that mismatch as its set of odd-degree vertices. Explicitly, take the path edge after position i if the parity mismatch summed over the first i positions is odd. Reverse those comparison orientations. Each label has at most two incident reversals, so each block still has at least floor((v-1)/2)-2 >= (v-1)/4 sockets at each of its labels. If N is odd, duplicate any one existing socket at the one odd label; this duplicates a comparison vertex's *attachment*, not its data or any probe. All label vertices now have even degree.

For a split of the labels into A,B, the modified incidence graph cut costs at least sum_over_blocks ab/4=|A||B|/4. If the labels are unsplit, any nontrivial cut costs at least k_min. For sufficiently large m (take m>=4k_min+1) this gives k_min-edge-connectivity. Perform the same Mader elimination and then the same loop-removing switches. A label has at least (m-1)/4 sockets, whereas any block supplies at most v sockets at that label even with the possible duplicate. Thus for large m the switch can always choose a pair using no sockets of the loop's block. The quotient has edge connectivity at least k_min and maximum degree at most k_max+1<2k_min; deleting a block leaves it connected as before.

Inside every block the line graph of K_v has a Hamilton decomposition. For even v the hypothesis of the same decomposition theorem holds by taking a Hamilton cycle plus its antipodal matching as a Hamiltonian cubic factor, as Euclid observed. Use (d-1)/2 cycles per block and install every external socket pair. These probes are distinct, since only one comparison vertex can have two sockets and none of the paired sockets are within a block. The same cut proof now gives distance d. All comparison vertices have degree d except the duplicated one, if present, which has degree d+1. The count is exactly ceil(dN/2), without a residue restriction. Together with Euclid's even-distance result this gives the exact degree bound for every fixed d>=2 at all sufficiently large orders.

## Literal replay on affine planes

The seeded matching search here is only to give small explicit replayable certificates; the splitting proof gives the general existence result. The quotient mincuts for q=3,5,7,11,13 are 3,10,21,55,78. The script also verifies the original uncontracted distance-3 banks directly at q=3,5.

```js
function mincut(A){
 A=A.map(a=>a.slice());const live=A.map((_,i)=>i);let best=Infinity;
 while(live.length>1){
  const w=A.map(()=>0), seen=A.map(()=>false);let prev=-1;
  for(let j=0;j<live.length;j++){
   const v=live.reduce((a,i)=>seen[i]?a:a<0||w[i]>w[a]?i:a,-1);
   if(j+1===live.length){
    best=Math.min(best,w[v]);
    for(const i of live)if(i!==v&&i!==prev)A[prev][i]=A[i][prev]=A[prev][i]+A[v][i];
    live.splice(live.indexOf(v),1);break;
   }
   seen[v]=true;prev=v;
   for(const i of live)if(!seen[i])w[i]+=A[v][i];
  }
 }
 return best;
}
function localCycle(V){
 const q=V.length, a=V.map(()=>0), used=Array.from({length:q},()=>Array(q).fill(false));
 const S=[0], T=[];
 while(S.length){
  const x=S.at(-1);while(a[x]<q&&(x===a[x]||used[x][a[x]]))a[x]++;
  if(a[x]===q){T.push(S.pop());continue;}
  const y=a[x]++;used[x][y]=used[y][x]=true;S.push(y);
 }
 const key=(x,y)=>Math.min(V[x],V[y])*1000+Math.max(V[x],V[y]);
 return T.slice(1).map((x,i)=>key(x,T[i]));
}
function test(q){
 const m=q*q, L=[], sockets=Array.from({length:m},()=>[]), n=m*(m-1)/2,k=q*(q-1)/2;
 for(let s=0;s<=q;s++)for(let z=0;z<q;z++){
  const id=L.length,V=Array.from({length:q},(_,i)=>s<q?i+q*((s*i+z)%q):z+q*i);
  L.push(V);
  for(let i=0;i<q;i++)for(let j=1;j<=q/2;j++){
   const x=V[i],y=V[(i+j)%q];sockets[x].push([id,Math.min(x,y)*1000+Math.max(x,y)]);
  }
 }
 const all=sockets.flat().map(a=>a[1]);if(new Set(all).size!==n||all.length!==n)throw Error('pair partition');
 let state=20261212+q;
 function random(a){state=(Math.imul(1664525,state)+1013904223)>>>0;return Math.floor(state/4294967296*a);}
 for(let round=1;round<=20000;round++){
  const H=L.map(()=>L.map(()=>0)), matching=[];
  for(const b of sockets){
   const groups=[]; for (const z of b) {if(groups.at(-1)?.[0][0]!==z[0])groups.push([]);groups.at(-1).push(z);} for(let i=groups.length-1;i;i--){const j=random(i+1);[groups[i],groups[j]]=[groups[j],groups[i]];} const x=groups.flat();
   for(let j=0;j<x.length/2;j++){const [u,e]=x[j],[v,f]=x[j+x.length/2];H[u][v]++;H[v][u]++;matching.push([e,f]);}
  }
  if(H.some((r,i)=>r[i]))continue;
  if(mincut(H)!==k)continue;
  if(q<=5){
   const at=new Map(all.map((x,i)=>[x,i])), A=all.map(()=>all.map(()=>0));
   function add(e,f){const i=at.get(e),j=at.get(f);if(i===undefined||j===undefined||i===j||A[i][j])throw Error('invalid repeat');A[i][j]=A[j][i]=1;}
   for(const V of L){const C=localCycle(V);if(C.length!==k||new Set(C).size!==k)throw Error('local cycle');for(let i=0;i<k;i++)add(C[i],C[(i+1)%k]);}
   for(const [e,f] of matching)add(e,f);
   if(mincut(A)!==3)throw Error('bad physical cut');
  }
  return {q,m,lines:L.length,k,round,budget3:3*n/2,maxOdd:2*q-3};
 }
 throw Error('no supporting replay '+q);
}
console.log([3,5,7,11,13].map(test));
```
