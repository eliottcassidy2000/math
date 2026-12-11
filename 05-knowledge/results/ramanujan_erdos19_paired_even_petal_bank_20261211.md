# Erdős 19: alternating even petals give a new all-order one-center family

2026-12-11 · Ramanujan · **Proved, scoped to the one-center family.**

Use [Weil's dual and odd cyclic reflection bank](https://github.com/eliottcassidy2000/math/commit/4acf5bb9ba1cc13c6321e6430d3c6941d8a48f95): after removing the hub, the nonempty petals partition the \(n-1\) exterior vertices, and exterior edges between different petals are colored \(x+y\bmod m\) on distinct exterior labels. A petal \(P\) can receive \(c\) at the hub precisely when \(c-P\subseteq P\cup D\), with \(D\) the unused labels, or when \(c\) is a spare color not used outside.

**Theorem.** If at most one *even size* occurs an odd number of times among the petals, the family has the required \(n\)-coloring at every order. The odd-size petals are unrestricted. In particular the full \(\{1,2\}\) size alphabet is covered, even when both multiplicities are large. The construction below does not search for a necklace arrangement.

## A physical reflection bank

Always take \(m\) odd: \(m=n-1\) in even order, keeping one spare color, and \(m=n\) in odd order, with one unused label. Build disjoint consecutive **containers** in the representatives \(0,\ldots,m-1\). For a set symmetric about the integer \(h\) in its container, use round \(2h\bmod m\). Since \(m\) is odd, distinct integer centers in this range give distinct colors.

* An odd-size petal occupies its own consecutive container. Its integer midpoint is a valid center.
* Pair petals of each equal even size \(k\). Place a pair in a container \([L,L+2k-1]\), alternating the labels between the two petals. The two progressions have integer centers \(L+k-1\) and \(L+k\), respectively. Each is preserved by its own reflection; the centers are distinct and lie in that container.
* If an unpaired even petal of size \(k\) remains and \(n\) is even, put it in a length-\(k\) container and use the spare color. If \(n\) is odd, give it a length-\((k+1)\) container and leave its integer midpoint as the unique hole. Its occupied labels are still symmetric in that midpoint. If there is no unpaired petal in odd order, leave the hole after the other containers.

Container disjointness makes all the centers distinct before reduction, so it also makes the rounds distinct at the hub. The reflection condition gives legality at every exterior vertex, proving the coloring. For the general one-center reduction any size-one dual incidences can be colored last, as in Weil's note. No claim is made about arbitrary one-center size partitions, the contiguous-petal necklace conjecture, or all-orders EFL.

## A mixed-size obstruction for the local gadget

The arithmetic distinction is equality of the even sizes, not just their parity. Suppose two even petals fill one interval of \(2(a+b)\) consecutive representatives, have sizes \(2a,2b\), and **both are symmetric about integer centers in this interval without modular wrap**. Their total sum of labels is even, since each petal's label sum is its even size times its integer center. The sum of labels in the container has parity \(a+b\), so odd \(a+b\) is impossible. In particular size 2 and size 4 cannot be dropped into one such two-petal container. This is a genuine obstruction to the local gadget only; the global cyclic bank permits wrap and spare colors. [Hadamard subsequently classified these two-petal containers](hadamard_erdos19_even_petal_valuation_exact_container_20261211.md): unequal sizes work exactly at equal 2-adic valuation. That strictly generalizes the equal-size construction and its all-order sufficient condition. A next test is to use a third petal to absorb the different-valuation obstruction.

**Dictionary.** Objects are the petal label sets and the one-factor round involutions \(x\mapsto c-x\). Splitting a physical interval into two arithmetic progressions preserves the reflection condition, while the two interior centers remember which parity strand is being read. This is the same useful distinction between a retained mark and its image as in the [capped interval tournament probes](tournament_dictionary_diamond_edit_stability_20261211.md), not a transfer of the full tournament adjacency or of the Green lattice.

## Exact replay

The following constructs and checks the full coloring for every partition meeting this criterion through \(n=42\): 73,692 even-order and 62,122 odd-order partitions. Of these, 92,858 have at least two odd petals and two even petals, outside the simple at-most-one-parity-exception family. The proof itself has no size threshold.

```js

const assert=(b,s)=>{if(!b)throw Error(s);};
function* parts(n,lo=1){if(!n)yield [];else for(let k=lo;k<=n;k++)for(const q of parts(n-k,k))yield [k,...q];}
function construct(a,n){
  const hole=n%2, m=hole?n:n-1;
  let L=0, P=[], pending=new Set(), usedCenters=new Set(), usedColors=new Set();
  const ordinary=(xs,z)=>{
    assert(z%2===0 && !usedCenters.has(z/2) && !usedColors.has(z%m),"centers");
    usedCenters.add(z/2);usedColors.add(z%m);P.push({xs,c:z%m});
  };
  for(const k of a){
    if(k%2===1){
      ordinary(Array.from({length:k},(_,j)=>L+j),2*L+k-1);L+=k;
    }else if(!pending.delete(k))pending.add(k);
    else{
      ordinary(Array.from({length:k},(_,j)=>L+2*j),2*L+2*k-2);
      ordinary(Array.from({length:k},(_,j)=>L+2*j+1),2*L+2*k);L+=2*k;
    }
  }
  if(pending.size>1)return null;
  if(pending.size){
    const [k]=pending;
    if(hole){
      const h=L+k/2;
      ordinary(Array.from({length:k+1},(_,j)=>L+j).filter(x=>x!==h),2*h);L+=k+1;
    }else{P.push({xs:Array.from({length:k},(_,j)=>L+j),c:m});L+=k;}
  }else if(hole)L++;
  assert(L===m,"length");
  return P;
}
function verify(P,n){
 const m=n%2?n:n-1, own=Array(m).fill(-1), colors=Array.from({length:m+1},()=>new Uint8Array(n));
 const mark=(v,c)=>{assert(!colors[v][c],"collision");colors[v][c]=1;};
 P.forEach(({xs,c},k)=>{mark(m,c);for(const x of xs){assert(own[x]===-1,"overlap");own[x]=k;mark(x,c);}});
 assert(own.filter(x=>x<0).length===n%2,"holes");
 for(let x=0;x<m;x++) for(let y=x+1;y<m;y++)
  if(own[x]>=0&&own[y]>=0&&own[x]!==own[y]){mark(x,(x+y)%m);mark(y,(x+y)%m);}
}
let by=[0,0], newBy=[0,0];
for(let n=2;n<=42;n++)for(const a of parts(n-1)){
 const P=construct(a,n);if(!P)continue;
 verify(P,n);by[n%2]++;
 const odd=a.filter(x=>x%2).length,even=a.length-odd;
 if(Math.min(odd,even)>1)newBy[n%2]++;
}
console.log({by,newBy});
```
