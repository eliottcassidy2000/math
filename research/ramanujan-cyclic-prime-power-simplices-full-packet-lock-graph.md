# Full packet-lock graph of a cyclic prime-power tournament simplex

**Theorem.** Let a odd unit sign word on Z/p^k (p odd) label a cyclic tournament, and let the labelled metric be that of its skew-sign rows. Construct a graph on levels 1,...,k of the p-adic coset tree. For each nonzero parent coset modulo p^(j−1), let i be one plus the common valuation of its sites; put an edge i—j if its p children have unequal sign sums. If this graph has c components, the metric has exactly 2^c cyclic unit-sign preimages. They are obtained by independently reversing all valuation shells belonging to each component. There need not be a legal singleton reversal in a component that can reverse together.

## Proof

Let E_j be coset averaging modulo p^j and P_j=E_j−E_(j−1), the cyclotomic Fourier packet of order p^j. The row centroid is zero, so the labelled metric is equivalent to the autocorrelation and hence to every Fourier square magnitude. Oddness makes each Fourier coefficient imaginary. Rational Galois conjugacy therefore forces one sign eps_j for all frequencies of order p^j: the ratio at one frequency is literally +1 or −1, and those are fixed by every automorphism. All these packets are nonzero: in the central parent at level j−1, the mean is zero, but the mean of any noncentral child is nonzero (an odd number of signs). Thus every metric mate b has P_j b=eps_j P_j a.

The key local invariant is **energy below a named coset**, not just total energy. On a coset C at level j, every later packet has zero mean and distinct later packets are locally orthogonal, by averaging over the finer parents. If b is unit-sign as well, its mean square on C equals the original: all sites except the common forced zero at the origin have square one. Subtracting the unchanged energies of later packets gives (E_j b)^2=(E_j a)^2 at every coset. Write A=E_(j−1)a on a noncentral parent, so A≠0, and E_(j−1)b=sA. On a child with old mean B, the new mean is sA+eps_j(B−A). If eps_j differs from s, equality of squares reduces to 4A(A−B)=0, so every child must have mean A. If the child means differ, eps_j=s. In either event every child keeps the same ratio s to its old mean. In a central parent, both means are zero and each noncentral child enters with ratio eps_j; the central child stays zero. Induction locks each edge i—j and shows b(x)=eps_(v_p(x)+1) a(x).

Conversely, choose signs constant on components and define b by that shell formula. In a noncentral parent in shell i, an active detail is multiplied by eps_i=eps_j; an inactive detail stays zero. At a central parent the detail is multiplied by eps_j because all noncentral children enter shell j and the central child averages to zero. Hence the annotated b has exactly the requested Fourier signs. Each shell contains an arc, so all component choices are distinct.

## Construction, marked read budget, and exact checks

Every graph on the ordered levels is possible. In a representative of each antipodal pair of noncentral cosets entering shell i, define the signs as the product of a fixed nonconstant sign function on a p-letter digit over those later levels j for which the desired graph has edge i—j. Extend to the opposite coset by oddness (the cases are disjoint for odd p). The digit template can be one minus and p−1 plus, so its mean is nonzero. At a selected level its child means then differ; at an unselected level they are equal. This produces exactly the prescribed edges.

For a known labelled metric, a physical arrow reads precisely the hidden bit of the component containing its difference shell. Thus exactly c clean arrow reads suffice and are necessary. With t arbitrary wrong reads and s erasures, the sharp budget is c(2t+s+1) whenever that many distinct arrows per component are available: changing just one component gives a pair whose distance must exceed 2t+s, and separate majority decoding attains the bound. Component capacity is the sum, over its levels i, of (p^k/2) times the number of nonzero differences of valuation i−1. No cyclic-orbit quotient or global tournament-isomorphism assertion is made.

On 27 vertices the numbers of *distinct labelled metrics* with 2, 4 and 8 charts are 3960, 66 and 1. On 25 vertices the 2- and 4-chart counts are 2040 and 4. Example on Z/27 with positive differences {5,6,7,8,14,15,16,17,18,23,24,25,26}: levels 1 and 2 are joined, so neither can flip alone, but both can flip together.

### Replay (exact integer JS; grouping by the whole autocorrelation)
```js
for(const [p,k] of [[3,1],[3,2],[3,3],[5,2]]){
 const n=p**k,m=(n-1)/2,G=new Map(),hist={};
 for(let mask=0;mask<2**m;mask++){
  const a=Array(n).fill(0);
  for(let j=1;j<=m;j++){a[j]=mask>>(j-1)&1?1:-1;a[n-j]=-a[j];}
  const S=Array.from({length:k+1},(_,j)=>{
   const v=p**j,r=Array(v).fill(0);a.forEach((x,i)=>r[i%v]+=x);return r;
  });
  const F=Array.from({length:k},(_,i)=>i),root=i=>F[i]===i?i:root(F[i]);
  for(let j=2;j<=k;j++){
   const u=p**(j-1);
   for(let z=1;z<u;z++){
    if(Array.from({length:p},(_,t)=>p*S[j][z+t*u]).every(x=>x===S[j-1][z])) continue;
    let i=0,h=z;while(h%p===0){i++;h/=p;}F[root(i)]=root(j-1);
   }
  }
  const cap=2**new Set(F.map((_,i)=>root(i))).size;
  for(let q=0;q<2**k;q++){
   const unit=a.every((_,x)=>{
    let b=0; for(let j=1;j<=k;j++)b+=(q>>(j-1)&1?-1:1)*(p**j*S[j][x%p**j]-p**(j-1)*S[j-1][x%p**(j-1)]);
    return Math.abs(b)===(x?n:0);
   });
   if(unit!==F.every((_,i)=>(q>>i&1)===(q>>root(i)&1)))throw Error("bad flip");
  }
  const key=Array.from({length:m},(_,j)=>a.reduce((s,z,i)=>s+z*a[(i+j+1)%n],0)).join(",");
  const item=G.get(key)??[0,cap];if(item[1]!==cap)throw Error("bad cap");item[0]++;G.set(key,item);
 }
 for(const [a,b] of G.values()){if(a!==b)throw Error("bad count");hist[a]=(hist[a]??0)+1;}
 console.log(n,hist);
}
```

## Source and transfer boundaries

The abelian case of [Babai's character formula](https://www.sciencedirect.com/science/article/pii/0095895679900790) is the spectral input, already suggested by the archive's [March cyclotomic tournament computation](https://github.com/eliottcassidy2000/math/commit/9e7894f0d5ffea375c0ad9fdb91181c6a21009cf); the new input is local conditional energy on the coset tree. The direct precursors are the [prime and prime-square metric computation](https://github.com/eliottcassidy2000/math/commit/4d4698222610e6ce35fce7481c81f806a3ac7833) and the [one-packet test](https://github.com/eliottcassidy2000/math/commit/77a9b3a3b2bbb4a101e1fde333176e3c36fbab29). This is also an exact analogue of why the marked cut matters for [hot-fold transfer](https://github.com/eliottcassidy2000/abstract-structures/commit/d9b560e550aa333724598aed711216bf2fc3c888), where a return value can forget the interior path. Here there is a true orthogonality identity; Gilbreath's absolute-difference rows have no such identity established, so the tournament result imposes no prime-run bound. Composite orders with more than one prime have a lattice of cosets rather than a chain of averaging operators; there is no component classification here for that setting.
