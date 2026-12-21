# Abelian checkpoint excursions have an irreversible nilpotence gate

Following [Euler's excursion target](https://github.com/eliottcassidy2000/math/blob/9fd6214ab56b493d84e065710a136d3e36d4934d/research/euler-tower-abelian-checkpoint-no-increment.md), a return to an abelian checkpoint after a nonabelian step is possible only through nilpotent rungs. This already forbids odd-prime noncyclic abelian registers and repeated dyadic cyclic lengths, regardless of the putative return time.

**Absorbing condition.** If a finite G is not nilpotent, G/Z(G) is not nilpotent: an upper central series in the quotient would give one in G. Since Inn(G) ≅ G/Z(G) embeds in Aut(G), and every subgroup of a finite nilpotent group is nilpotent, Aut(G) is not nilpotent either. This continues forever. Thus any orbit that ever becomes nonnilpotent cannot later reach even a nilpotent checkpoint.

**Exact first-step classification.** For finite abelian A, Aut(A) is nilpotent exactly when every odd-primary summand is cyclic and the 2-primary part is a direct sum of cyclic groups of pairwise distinct orders.

- For an odd prime p and any two nonzero cyclic p-power summands, take a homomorphism h from one to the other of order p. Its shear 1+h has order p, and negating exactly one of the two summands conjugates it to its inverse. They generate a dihedral subgroup of order 2p, nonnilpotent. This works for unequal summand lengths too. An odd cyclic Sylow has abelian automorphism group.
- If two equal cyclic 2-power summands occur, the matrices [[0,-1],[1,-1]] and [[0,1],[1,0]] generate S₃ on those coordinates and act as identity on the rest. Reduction mod 2 distinguishes all six matrices. Thus the automorphism group is not nilpotent.
- For distinct cyclic dyadic orders, write coordinates in increasing exponent. An entry from a smaller exponent into a larger one is even in the larger target. On A₂/2A₂, every automorphism therefore gives an upper triangular matrix with diagonal 1. Its image is a 2-group. The kernel is all 1+f with f(A₂)⊆2A₂: such f is nilpotent since its kth iterate lands in 2^k A₂. The kernel has size |Hom(A₂,2A₂)|, a power of two. Thus Aut(A₂) is a 2-group. Automorphisms of the primary summands split, proving sufficiency.

Hence if a nonabelian excursion returns to an abelian checkpoint, its initial abelian checkpoint must have an odd cyclic part and distinct dyadic invariant factors. The theorem does not say such a checkpoint successfully returns. It also identifies a structural reason tournament rules can be deceptive: ordinary finite tournament automorphism groups are odd (no arc-preserving involution); an odd-primary repeated register fails here not because a tournament arcs rule cannot represent its states, but because actual Aut introduces a nonnilpotent involution–shear interaction. This is a check on compiler proposals, not an obstruction to nonabelian checkpoints in general.

**Minimal next targets.** For A=C₂⊕C_{2^k}, or more generally a sparse dyadic partition, classify whether the second or later automorphism group breaks nilpotence, reaches an abelian group, or remains in a permanently nonabelian nilpotent path. Adding an odd cyclic factor is harmless only as long as its own iterates do not introduce repeated prime-power factors into a shared Sylow; the first-step theorem does not authorize ignoring that later mixing.

## A first sparse dyadic family hits the gate at step two

For A=C₂⊕C_(2^k), k≥4, write a general automorphism as (u,v)↦(u+bv mod 2, 2^(k−1)cu+dv mod 2^k), with b,c∈F₂ and d odd. The two elementary shears x,y are involutions; their commutator is the central scalar ω=1+2^(k−1) on the large coordinate. Every odd scalar is central, visibly from the formula, and the shears plus unit scalars generate. Using the usual cyclic unit decomposition, write G=Aut(A)=C₂×⟨x,y,z⟩ with z central of order 2^(k−2) (scalar 5), x²=y²=1, [x,y]=z^(2^(k−3))=ω; the separate C₂ is scalar −1. These relations give the correct order and no extra relations.

Put w=z^(−2^(k−4)), so w²=ω. The assignment x↦y, y↦xyw fixes all unit scalars and preserves these relations, in particular (xyw)²=ωw²=1. It generates G with the fixed scalar units, hence is an automorphism. It acts as a three-cycle on the nonzero vectors of G/Z(G)≅F₂². Swapping the two shears is also an automorphism, inducing a transposition. The action on G/Z(G) is therefore onto S₃, so Aut²(A) is nonnilpotent. By absorption, **every ordinary tower from C₂⊕C_(2^k), k≥4, misses all later abelian checkpoints despite having a 2-group at its first step**. For k=2 the first group is D₈ and repeats; for k=3 the first group is D₈×C₂ and this square-root argument does not apply.

## The remaining k=3 case: finite certificate at step three

For A=C₂×C₈, Aut(A)=D₈×C₂ by the shear presentation above (the commutator scalar and the independent scalar −1 each have order two). The next two automorphism groups have orders 64 and 384, respectively. To conclude nonnilpotence from the latter, note the order-64 group H has center of order 2. An automorphism commuting with Inn(H) acts trivially on H/Z(H). It also acts trivially on Z(H) because it has order two as a group. Such central automorphisms embed under α↦(h↦h⁻¹α(h)) in Hom(H,C₂); composition corresponds to addition. Thus no order-three automorphism commutes with Inn(H). If Aut(H) were nilpotent, its Sylow 3-subgroup would commute with the 2-subgroup Inn(H), a contradiction. Together with k=2 (constant D₈ after step one), k≥4 (previous section), and k=1 (S₃), this excludes every abelian return in the entire family C₂×C_(2^k) for k≥1.

Replay the order and center counts below. It exhausts assignments of generator images. The word reconstruction is forced by such an assignment; commuting with right multiplication by each generator is exactly the homomorphism test, since those generators reach every element. The extra order tests discard only impossible images.

```js

function info(T){
 const n=T.length;const gen=[];let words=[[]], elems=[0], seen=new Set(elems);
 for(let g=1;g<n;g++)if(!seen.has(g)){gen.push(g);for(let i=0;i<elems.length;i++)for(let j=0;j<gen.length;j++){const a=T[elems[i]][gen[j]];if(!seen.has(a)){seen.add(a);elems.push(a);words.push([...words[i],j]);}}}
 const order=(x)=>{let a=x,k=1;while(a){a=T[a][x];k++}return k};
 const inv=Array.from({length:n},(_,x)=>T[x].indexOf(0));
 const cen=Array.from({length:n},(_,x)=>x).filter(x=>T[x].every((v,y)=>v===T[y][x]));
 const auto=[];let tried=0;
 function go(g){
 if(g.length===gen.length){tried++;const p=Array(n);for(let j=0;j<n;j++)p[elems[j]]=words[j].reduce((a,i)=>T[a][g[i]],0);
 if(new Set(p).size===n&&p.every((x,i)=>g.every((y,j)=>p[T[i][gen[j]]]===T[x][y])))auto.push(p);
 return}
 for(let i=1;i<n;i++)if(order(i)===order(gen[g.length])&&g.every((x,j)=>order(T[x][i])===order(T[gen[j]][gen[g.length]])))go([...g,i]);}
 go([]);
 const hist={};for(let i=0;i<n;i++)hist[order(i)]=(hist[order(i)]||0)+1;
 return {n,gen,order,cen,auto,tried,hist};
}
function next(T, d){
 const idx=new Map(d.auto.map((x,i)=>[x.join(),i]));
 return d.auto.map(p=>d.auto.map(q=>idx.get(q.map(x=>p[x]).join())));
}
// encode D8×C2 as x + 4e + 8c; x translation modulo 4.
let T=Array.from({length:16},(_,a)=>Array.from({length:16},(_,b)=>((a&3)+((a&4)?-(b&3):(b&3))&3)|((a^b)&12)));
for(let k=0;k<4;k++){if(T.length>256)break;const d=info(T);console.log({n:d.n,gen:d.gen,center:d.cen.length,aut:d.auto.length,tried:d.tried,hist:d.hist});if(d.auto.length>256)break;T=next(T,d);}

```
