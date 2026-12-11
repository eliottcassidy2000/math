# The dodecahedral lift is exceptional in an exact binary-rank family

[Riemann's oriented square lift](riemann_pollock_oriented_square_dodecahedral_lift_20261211.md) and its [integer Smith calculation](hardy_pollock_dodecahedral_lift_hodge_and_smith_20261211.md) extend to every even k. The wider family brings back two-torsion: the dodecahedron is the only nontrivial undirected member without it. The key is that keeping individually unpaired versus jointly occupied slots, as in [Lagrange's multifactor split model](https://github.com/eliottcassidy2000/math/blob/2bb1b757e56377f944cfbe2788794557cae465d7/05-knowledge/results/lagrange_erdos52_multifactor_split_gaussian_bessel_staircase_20261211.md), also makes the rank problem separable. Here the split is a deterministic normal form, not a Poisson transfer.

## Construction and exact rank

Start with the odd graph on k-subsets of an ordered (2k+1)-set, adjoining an edge when the subsets are disjoint. Lift each vertex to its two orientations. For disjoint subsets A,B and remaining slot s, the edge keeps or swaps the sheet according to the sign of the completed frame (A,B,s). The rule gives an undirected graph for even k, since exchanging the two blocks has sign (−1)^(k²); for odd k the same ordered rule instead defines a directed lift.

Let
```
B_k = binom(2k,k),
R_0 = 0,   R_k = 2 R_(k−1) + binom(2k−2,k−1).
```
The binary adjacency of the lift has rank **2 B_k + R_k**, for every k≥1 (as a directed matrix when k is odd). Its rational rank is binom(2k+1,k)+B_k. Thus the number of nonzero integer Smith factors divisible by 2 is exactly binom(2k,k−1)−R_k. This is zero at k=2 and positive at all even k≥4. For k=2,4,6 the binary ranks are 16,188,2432; the corresponding counts of even nonzero Smith factors are 0,8,208. This does not give higher 2-adic valuations.

## The connecting map is multiplication by a symplectic bivector

Over F₂, write the group ring of the sheet swap as F₂[g]/(g²−1)=F₂[ε]/(ε²), with g=1+ε. Use an ordered algebra of square-zero generators e_i with the commutation rule e_j e_i=g e_i e_j for j>i. In each degree the sorted monomials form a free basis over the sheet ring. If u=Σe_i, multiply on the left by u from degree k to k+1, and then take the signed complement. The complement is a permutation with unit sheet factors, so changes no rank. Its product with left multiplication gives the stated completed-frame signs (moving the extra singleton from first to last is even).

Before the complement, write the degree-raising operator as d=d₀+εD. Here d₀ is ordinary exterior multiplication by u in characteristic two, with rank B_k. On the two coefficient layers d sends (x,y) to (d₀x,Dx+d₀y). Hence its rank is 2B_k plus the rank of the map from ker d₀ to coker d₀ induced by D. Explicitly let
```
ω = Σ_(i<j) e_i∧e_j .
```
In the sheet algebra, u²=εω. In adjacent degrees it follows that Dd₀+d₀D=ω∧. The ordinary exterior complex for nonzero u is exact, so every x in ker d₀ has the form u∧z. Identifying z modulo u with Λ^(k−1)(V/⟨u⟩), the connecting map is exactly multiplication by the image of ω into Λ^(k+1)(V/⟨u⟩).

In a basis of the quotient obtained by eliminating the last generator via u=0, the projected bivector has coefficient 1 at every off-diagonal pair: the terms using the eliminated generator sum to zero. The corresponding alternating matrix in even dimension 2k is I+J and is invertible over F₂. Thus there are k symplectic pairs (a_i,b_i) in which ω is Σ a_i∧b_i.

## Counting the rank

Fix the pairs containing exactly one generator, with s such pairs and 2^s choices of which generator they contain. The other j=k−s pairs are empty or full. On this sector multiplication by ω adds one full pair, so it is ordinary exterior multiplication by the all-ones element on j slots. At input degree k−1 we must have j odd and exactly (j−1)/2 full pairs. The sector contributes binom(j−1,(j−1)/2) to rank. Summing gives
```
R_k = Σ_(j odd) binom(k,j) 2^(k−j) binom(j−1,(j−1)/2).
Σ_(k≥0) R_k z^k = z / ((1−2z) sqrt(1−4z)).
```
The series follows by the binomial-transform formula and yields the recurrence. For k≥3 the sector with j=3 has a nonzero kernel, giving strict deficiency from binom(2k,k−1); for k=2 all qualifying sectors have j=1 and are injective.

For rational rank the deck-odd part is signed complement after exterior multiplication by the primitive u, so has rank B_k. The unsigned odd-graph adjacency is rationally invertible: filter functions on k-subsets by the span of indicators φ_J(T)=[J⊆T] with |J|≤j. The adjacency sends φ_J to (k+1−j)[T∩J=∅], whose expansion by inclusion-exclusion is (−1)^j(k+1−j)φ_J plus smaller levels. All these scalars are nonzero and the filtration reaches the entire space. Sum the two rational ranks (where 2 is invertible), then compare with the characteristic-two calculation. This carrier generalizes the oriented graph lift, not a family of Platonic solids or an arithmetic Pollock solution.

## Replay

Constructs the actual sheet lift and eliminates binary rows for k=1,…,6. It tests the unoriented base rank and the full lift rank in each case.

```js
function rank(A){const p=new Map;for(let row of A){while(row){const b=row&-row;if(!p.has(b)){p.set(b,row);break;}row^=p.get(b);}}return p.size;}
function chart(k){
 const n=2*k+1,N=1<<n,list=[];
 for(let i=0;i<N;i++){let x=i,c=0;while(x){x&=x-1;c++;}if(c===k)list.push(i);}
 const index=new Map(list.map((m,i)=>[m,i])), A=[],F=[];
 for(const a of list){
  const comp=N-1-a;
  let ax=0n,px=0n,nx=0n;
  for(let all=comp;all;all&=all-1){
   const z=all&-all,b=comp^z,j=index.get(b);
   let parity=0;for(let i=0;i<n;i++)if(a>>i&1){for(let h=0;h<i;h++)parity^=b>>h&1;}
   for(let i=0;i<n;i++)if((a|b)>>i&1)parity^=+(1<<i>z);
   ax|=1n<<BigInt(j);if(parity)nx|=1n<<BigInt(j);else px|=1n<<BigInt(j);
  }
  A.push(ax);F.push([px,nx]);
 }
 const m=BigInt(list.length),L=F.map(([p,n])=>p|(n<<m)).concat(F.map(([p,n])=>n|(p<<m)));
 return {k,m:String(m),base:rank(A),lift:rank(L)};
}
function choose(n,k){let v=1;for(let i=1;i<=k;i++)v=v*(n+1-i)/i;return v;}
let R=0;
for(let k=1;k<=6;k++){
 R=2*R+choose(2*k-2,k-1);
 const row=chart(k), expected=2*choose(2*k,k)+R;
 if(row.base!==choose(2*k,k)||row.lift!==expected)throw Error("rank");
 console.log({...row,expected});
}
```
