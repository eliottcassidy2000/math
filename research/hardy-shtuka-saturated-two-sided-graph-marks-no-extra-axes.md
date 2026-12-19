# Saturated two-sided graph marks attain optimal rank with zero auxiliary axes

[Euler's paired-color construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5a2ebee9c767455f07ff0d6cf27253d2b34640ff/research/euler-two-sided-graph-mark-optimal-rank-with-bounded-height.md) uses up to k extra untested axes in general. **For the complete graph on 2^k−1 coordinate axes, optimal rank k is attainable on the original axes alone.** The result also holds for any graph of chromatic number 2^k−1 with a proper coloring in which every class has odd size. The construction has entry height at most k.

Index the axes by nonzero binary vectors x of length k. The columns of U are x, and the rows of V are E(x)π(x)^T with sign E and a permutation π of the same nonzero binary labels. We construct UV=Σ_x E(x)xπ(x)^T=I_k. Then P=VU is an integral idempotent of rank k. Its primal and dual lines remain primitive, and every marked pair is independent at every prime: distinct nonzero binary columns have a unit two-by-two minor, and signs do not change it. U is injective on the image of V and V is injective because UV=I; the same holds for the transposes in the opposite order, so these label tests really certify the two projected line banks. Reduction at 2 gives the matching rank lower bound by counting nonzero colors.

## Cancel first, then swap labels

Use the usual bit-mask ordering 1,…,7 for the three low coordinates. On this initial three-cube take π=(3,6,1,5,4,2,7) as the ordered list of images, with sign + except at 7. A direct sum gives I_3; the negative label 7 remains fixed. For k=2 use π=(2,1,3) with signs (−,−,+), and k=1 is the identity.

For k≥3 begin on the whole cube with π the identity and E(x)=(-1) raised to the number of ones in the three low coordinates. The signed Gram sum is zero: each coordinate product x_i x_j depends on at most two of those three bits, leaving a free sign cancellation. Omitting x=0 has no effect. Replace the labels on the slice of all-zero high bits by the three-cube solution. The slice previously contributed zero, so the new pairing is diag(I_3,0).

For each remaining coordinate j choose a disjoint cube edge {x,y} in direction j with E(x)=E(y)=−1 and π(x)=x, π(y)=y. Swapping only their dual labels adds (x−y)(x−y)^T=e_j e_j^T to the pairing. Such edges can be chosen simultaneously:
- With one high bit, use the edge based at mask 7.
- With two high bits, use different one-hot low masks for the two edges, starting each edge with the other high bit set.
- With d≥3 high bits, fix low mask 7. In the cyclic order of the high bits use the edge from e_(j+1) to e_(j+1)+e_j. The one-hot ends are distinct, and the two-hot ends are distinct for d≥3.

The result is UV=I_k with no enlargement. To extend to odd color classes, replace a label pair by its copies and distribute signs with signed sum E(x) in that class. This preserves the pairing and all edges. The result does not say the same construction works for arbitrary nonsaturated palettes or even color classes.

The numerical seven here is the number of nonzero binary length-three labels (the Fano point set), linked through the actual marked coordinates rather than by an equality of unrelated counts. Related archive: [three named coordinate marks vs four](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d7816326c12c5e22640c4d945d0bda2c273679fb/research/coordinate-hypergraph-marks-through-quadruples.md) and [two-sided pairing defect](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f333e86733db43d73676efd859285b91872ff2f3/research/two-sided-coordinate-marks-sign-and-completion-budget.md).

```js
function make(k){
 const N=2**k-1, bit=(t,j)=>(t>>j)&1;
 const E=Array.from({length:N+1},(_,x)=>x===0?0:((bit(x,0)+bit(x,1)+bit(x,2))%2?-1:1));
 const V=E.map((_,i)=>i);
 if(k===1)return [V,[0,1]];
 if(k===2)return [[0,2,1,3],[0,-1,-1,1]];
 for(let i=1;i<=7;i++){V[i]=[0,3,6,1,5,4,2,7][i];E[i]=i===7?-1:1}
 const d=k-3, swap=(x,y)=>{if(E[x]!==-1||E[y]!==-1||V[x]!==x||V[y]!==y)throw Error([k,x,y]);[V[x],V[y]]=[V[y],V[x]]};
 if(d===1)swap(7,15);
 if(d===2){swap(1|16,1|16|8);swap(2|8,2|8|16);}
 if(d>=3)for(let j=0;j<d;j++){const z=1<<(3+((j+1)%d));swap(7|z,7|z|(1<<(3+j)));}
 return [V,E];
}
for(let k=1;k<=13;k++){
 const [V,E]=make(k),N=2**k-1,A=Array(k*k).fill(0);
 for(let t=1;t<=N;t++)for(let i=0;i<k;i++)if(t>>i&1)for(let j=0;j<k;j++)if(V[t]>>j&1)A[i*k+j]+=E[t];
 if(V.length!==new Set(V).size||A.some((x,i)=>x!==+(Math.floor(i/k)===i%k)))throw Error(k);
}
```
