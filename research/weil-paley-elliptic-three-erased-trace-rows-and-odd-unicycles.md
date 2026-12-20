# Recovering a missing principal block of a Paley elliptic trace table

Take the [completed fixed-edge trace table](https://github.com/eliottcassidy2000/math/blob/f1b00549b222d8f3868ea52d2bfcae57858af12e/research/erdos-paley-elliptic-fixed-edge-trace-spectrum.md) for q ≥ 7, q ≡ 3 mod 4, and restrict the columns as well as the rows to U=F_q minus {a,b}. Its entries are centered quartic elliptic traces off the diagonal, with the diagonal given by the named arcs. The table is symmetric. Its parent table's nonzero-coefficient relation supplies the known vector η such that Mη=0 also on this square restriction.

**Erasure theorem.** Any three whole rows can be reconstructed at no added trace cost, using the corresponding observed columns, the prescribed diagonals, and the fixed-edge relation. If k≥3 rows are missing, precisely k(k−3)/2 further off-diagonal observations suffice and are necessary *in the model using just those promises*. For k≤2 the additional cost is zero. In particular four erased rows cost two mutual traces, neither zero nor one in that model.

More generally, form the graph of entries still unread inside the missing principal block, one edge per unordered pair. Reconstruction from these promises is unique exactly when each connected component is a tree, isolated vertex, or a unicyclic graph whose cycle is odd. Hence for an optimal pattern at k≥3 one may leave a triangle with all remaining vertices attached as leaves. One can also leave several disjoint odd unicycles. The actual entries can obey additional arithmetic relations, and this does not rule out stronger algorithms exploiting those.

## Proof

Symmetry already gives every erased entry with at least one surviving endpoint, and the diagonal costs no trace. For an unread pair i,j put w_ij=η_iη_j M_ij. Subtract all known entries from the ith weighted relation, multiply by η_i, and call the resulting right side t_i. Then
```
sum over j with unread ij of w_ij = t_i .
```
This is the ordinary unsigned vertex-edge incidence matrix. All η_i are nonzero. A leaf equation forces its lone edge, so peel leaves. A remaining odd cycle is invertible, by alternating substitution followed by one division by 2. An even cycle has its alternating signed edge perturbation in the kernel. Any connected component with more than one cycle has more edges than vertices, so also has a kernel. This proves the graph criterion over Q or any field of odd characteristic where the η_i are units.

For a fully missing k×k block with k≥3, the incidence matrix of K_k has rank k because of the triangle-plus-leaves minor. Its kernel dimension is binom(k,2)−k. Each added observation gives at most one independent scalar equation. In the four-vertex case two independent alternating four-cycles span the ambiguity. Their perturbations can be made integral by multiplying by a common denominator, although they need not be realizable by elliptic traces. For three vertices the formulas are w_12=(t_1+t_2−t_3)/2 and its permutations. The factor 2 is a genuine integral obstruction to arbitrary right-hand sides: the total residual on an odd-unicyclic component must be even. Leaf elimination and the final division show this is the only obstruction in the *scaled* variables; reconstruction of M additionally requires divisibility by the corresponding η_iη_j.

The marked edge plays two roles: it fixes the nonzero weights and gives collision data without new curve evaluations. This is a concrete local bridge between elliptic trace tables and tournament arcs. It does not infer rational rank or BSD, or assume uniqueness after discarding the collision metadata. Three transfers from the atlas apply separately: named lattice scaling preserves eligibility of a division, the rooted observation graph determines what can be recovered, and the single-cycle transport criterion distinguishes an odd cycle's invertible seam from an even cycle's free direction.

## Exact replay over prime fields

```js
const pc=(q,a,b)=>{
 const chi=new Int8Array(q).fill(-1);chi[0]=0;
 for(let i=1;i<q;i++)chi[i*i%q]=1;
 const H=(i,j)=>BigInt(chi[(i-j+q)%q]);
 const U=Array.from({length:q},(_,i)=>i).filter(i=>i!==a&&i!==b);
 const s=H(b,a), eta=U.map(i=>1n-s*H(i,a)+s*H(i,b));
 const M=U.map(c=>U.map(d=>U.reduce((z,x)=>z+H(x,a)*H(x,b)*H(x,c)*H(x,d),0n)));
 const chk=v=>{if(!v)throw Error("trace reconstruction");};
 const recover=(S,read)=>{
  const lost=new Set(S),r=new Map;
  for(const i of S)r.set(i,-U.reduce((z,_,j)=>z+((!lost.has(j)||j===i)?eta[i]*eta[j]*M[i][j]:0n),0n));
  const X=new Map;
  const key=(i,j)=>[Math.min(i,j),Math.max(i,j)].join(",");
  const add=(i,j,w)=>{
   chk(w%(eta[i]*eta[j])===0n);
   X.set(key(i,j),w/(eta[i]*eta[j]));
   r.set(i,r.get(i)-w);r.set(j,r.get(j)-w);
  };
  if(S.length===2)add(S[0],S[1],r.get(S[0]));
  if(S.length>=3){
   const [i,j,k,...leaves]=S;
   for(let p=0;p<S.length;p++)for(let z=p+1;z<S.length;z++){
    const v=S[p],w=S[z];
    if(p===0||z<3)continue;
    add(v,w,eta[v]*eta[w]*read(v,w));
   }
   for(const d of leaves)add(i,d,r.get(d));
   const twice=r.get(i)+r.get(j)-r.get(k);
   chk(twice%2n===0n);
   add(i,j,twice/2n);add(i,k,r.get(i));add(j,k,r.get(j));
  }
  chk([...r.values()].every(x=>x===0n));
  for(let p=0;p<S.length;p++)for(let z=p+1;z<S.length;z++)
   chk(X.get(key(S[p],S[z]))===M[S[p]][S[z]]);
 };
 const n=U.length, R=(...a)=>recover(a,(i,j)=>M[i][j]);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   R(i,j);
   for(let k=j+1;k<n;k++){R(i,j,k); if(k+1<n)R(i,j,k,k+1);}
 }
 R(...Array.from({length:n},(_,i)=>i));
};
for(const q of [7,11,19,23,31]){pc(q,0,1);pc(q,2,q-1);}
```
