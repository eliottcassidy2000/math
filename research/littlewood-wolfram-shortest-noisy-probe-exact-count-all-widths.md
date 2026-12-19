# Counting all shortest noisy one-update probes at every width

The [radius-one Euler-circuit result](https://github.com/eliottcassidy2000/math/blob/0314bcd3fe5e262e521a40d9ca7a7e9872e36786/research/cauchy-wolfram-one-update-fault-tolerant-seed.md) gives 2,000 shortest probes against one error. Here is the exact count at any neighborhood width ℓ and alphabet size q, with all-zero reports read separately in the vacuum. Let m=2t+e+1 for t wrong reports and e flagged erasures, and V=q^(ℓ−1). Up to translation, the minimum occupied span and the number of seeds attaining it are

    span = (q^ℓ−1)m − (ℓ−1),
    count = multinomial((q−1)m; m,…,m) · multinomial(qm; m,…,m)^(V−1) / V.

The first multinomial has q−1 parts, the second has q. For binary neighborhoods this becomes `binom(2m,m)^(2^(ℓ−1)−1) / 2^(ℓ−1)`. At binary radius two (ℓ=5), it gives **2,048** clean shortest probes of span 27, or **2,048,000,000,000,000,000** shortest probes of span 89 against one wrong report.

## Why the count is an integer

Two rules can differ only on one neighborhood, so every nonzero neighborhood has to be visited at least m times. Padding either end of a seed by ℓ−1 zeros gives span+ℓ−1 transition windows; hence the lower bound. At equality there are exactly m copies of each nonzero edge of the de Bruijn graph and no zero loop. The shortest seeds are exactly its Euler walks rooted at the all-zero vertex. After padding removal each begins and ends with a nonzero symbol. The graph is strongly connected after deleting the zero loop and each vertex is balanced.

The original adjacency A satisfies A^(ℓ−1)=J: there is exactly one suffix-writing path of length ℓ−1 from each vertex to each other vertex. Consequently the directed Laplacian qI−A has nonzero eigenvalues q with multiplicity V−1. Its diagonal cofactors are all the same (the graph is balanced); the directed matrix-tree theorem gives q^(V−1)/V rooted arborescences. Removing the zero loop does not change this Laplacian. Multiplying each edge by m multiplies the tree count by m^(V−1). For ℓ=1 the graph is a single vertex and the tree count is one.

Temporarily label the m parallel copies of every edge. A rooted Euler walk chooses each nonroot vertex's last outgoing edge as an arborescence into the root, orders its other outgoing edges freely, and orders all root edges freely. Conversely those choices determine the walk: following the ordered edge lists cannot exhaust the root and leave an unused vertex, because its designated last edge still leads towards the root. Thus multiply the tree count by `((q−1)m)! · ((qm−1)!)^(V−1)`. Divide by `(m!)^(q^ℓ−1)` to forget the edge-copy names, giving the displayed answer.

If m is odd and ℓ≥3, none of these shortest probes is fixed by reflection: a palindromic padded word pairs every window with its reverse, and only the single middle window, if present, can account for an odd occurrence count of a palindromic type. At least two nonzero palindromic types would need odd counts. Thus in that regime allowing reflection as well as translation simply halves the count.

This is truth-table identification on chosen public test inputs, not a conclusion about the fixed-impulse Rule 30 prizes. The small cases below independently enumerate unlabeled Euler walks.

```js

const fact=n=>{let x=1n;for(let i=2;i<=n;i++)x*=BigInt(i);return x;};
const mult=(q,m)=>fact(q*m)/fact(m)**BigInt(q);
function formula(q,l,m){const V=BigInt(q)**BigInt(l-1),E=V*BigInt(q)-1n;
 return {span:E*BigInt(m)-BigInt(l-1),count:mult(q-1,m)*mult(q,m)**(V-1n)/V};
}
function tours(q,l,m){
 const V=q**(l-1),C=Array(q*V).fill(m);C[0]=0;
 let out=0n;function go(v,r){if(!r){out+=BigInt(v===0);return;}
  for(let s=0;s<q;s++){const e=q*v+s;if(!C[e])continue;
   C[e]--;go(e%V,r-1);C[e]++;
  }
 }go(0,(q*V-1)*m);return out;
}
for(const [q,l,m] of [[2,3,1],[2,3,2],[2,3,3],[2,4,1],[3,2,1],[3,2,2]]){
 const x=formula(q,l,m),y=tours(q,l,m);if(x.count!==y)throw Error([q,l,m]);
 console.log({q,l,m,span:String(x.span),count:String(y)});
}
```
