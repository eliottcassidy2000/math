# First odd-prime escape for the rank-two abelian boundary

For A_a=C₂×C_(2^a), consider the ordinary finite stages G₀=A_a and G_(i+1)=Aut(G_i), without identifying stages via the canonical maps. Then:

| a | First exit from 2-groups |
|---|---|
| 1 | stage 1, Aut(C₂²)=S₃ |
| 2 | none: stage 1 is D₈ and stays that abstract type |
| 3 | stage 3; the stage orders are 16,16,64,384 |
| a≥4 | stage 2, of order 3·2^(a+4) |

This is an explicit forward obstruction, complementing [Weil's backward exclusion of every low-rank abelian phase from a nontrivial loop](https://github.com/eliottcassidy2000/math/blob/b759b44d0839bd81f1a163c0d7f6d757c54d925f/research/weil-automorphism-loops-no-low-rank-abelian-phase.md) and strengthening the [quantitative rank-two growth estimate](https://github.com/eliottcassidy2000/math/blob/582af00c4116e784eaf1b00de4bb8ddbf673d524/research/hardy-automorphism-loop-abelian-phase-forces-order-drop.md) along this specific boundary. It does not assert that prime support never shrinks outside a nilpotent loop, nor an equivalence with Collatz. [Hamkins](https://arxiv.org/abs/math/9808014) distinguishes abstract integer-stage repetition from genuine transfinite termination.

## The even-power central product gives an order-three symmetry

For a≥3 use Hardy's explicit matrix decomposition G₁=C₂×(D₈ ◦ C_(2^(a−2))). Put b=a−2. Let x,y be the two involutive dihedral generators; let z be the central cyclic generator and w the additional central involution. Put c=z^(2^(b−1)). The shared dihedral involution satisfies [x,y]=c and (xy)²=c. The center is Z=⟨z,w⟩ and the quotient by Z is C₂² on x,y.

For b≥2 choose t=z^(2^(b−2)), so t²=c. The map x→y, y→xyt, with z and w fixed, respects the two involution relations and the commutator. Its third power fixes both x and y, so it has order exactly three. This is the structural reason the new prime can appear after two steps.

To count the whole next group, every automorphism of Z preserves c: 2^(b−1)Z=⟨c⟩ is characteristic. For any of the six basis images in G₁/Z and any automorphism of Z, each image of x and y has exactly four central adjustments giving square 1. The unadjusted square of a representative is either 1 or c, both in Z², and the kernel of squaring on Z has size four. The commutator of any basis lifts is c by the nondegenerate alternating form on C₂². Thus the choices all respect the defining relations and map onto both Z and its quotient, and every automorphism is counted once. The automorphism group of Z=C₂×C_(2^b) has order 2^(b+1) from the same two-shear matrices used in stage one. Therefore |G₂|=6·16·2^(b+1)=3·2^(a+4).

For b=1 the center is elementary abelian of order four. There is no central square correction: exactly two of the three nonzero classes have involutive lifts, so an induced quotient map has two choices. The action on Z must fix c and also has two choices. All four lifts of each of x,y now work for each admissible pair of actions. This gives 2·2·16=64, with no odd prime yet. The next stage is computed by the explicit generator-image certificate below. It exhibits an order-three automorphism and counts all 384.

## Exact finite certificate for a=3

Represent D₈×C₂ by (i,j,k) with i mod 4 and j,k mod 2. Multiply by the sign action of j on the next i, and add the two binary coordinates. Build the first automorphism table by trying all generator images of the same orders as the generators. A permutation extends those images iff it preserves every right-generator edge, which implies preservation of every product by factorization into the generators. Apply the same enumeration to the resulting table.

```js
function dihedralTimesC2(){
const G=(a)=>[a&3,a>>2&1,a>>3&1];
const mul=(a,b)=>{const [i,j,k]=G(a),[l,m,n]=G(b);return ((i+(j?-l:l))&3)|((j^m)<<2)|((k^n)<<3)};
return Array.from({length:16},(_,a)=>Array.from({length:16},(_,b)=>mul(a,b)));
}
function aut(T){
 const n=T.length, inv=Array.from({length:n},(_,i)=>T[i].indexOf(0));let gg=[],seen=[0],from=[];
 function add(g){let len=seen.length;gg.push(g);const h=gg.length-1,has=new Set(seen);for(let q=0;q<seen.length;q++)for(let k=0;k<=h;k++){let s=T[seen[q]][gg[k]];if(!has.has(s)){has.add(s);from[s]=[seen[q],k];seen.push(s);}}return len;}
 function closure(gs){const b=[0],h=new Set(b);for(let q=0;q<b.length;q++)for(const g of gs){const s=T[b[q]][g];if(!h.has(s)){h.add(s);b.push(s);}}return b.length;}
 while(seen.length<n){const cur=new Set(seen);let bg=-1,bl=0;for(let g=1;g<n;g++)if(!cur.has(g)){const l=closure([...gg,g]);if(l>bl){bg=g;bl=l;}}add(bg);}
 const ord=T.map((r,i)=>{let k=1,u=i;while(u!==0){u=r[u];k++;}return k;});
 const cand=gg.map(i=>ord.map((v,j)=>v===ord[i]?j:-1).filter(j=>j>0));
 const all=[], V=[], used=new Set();
 function run(i){if(i<gg.length){for(const j of cand[i])if(!used.has(j)){V[i]=j;used.add(j);run(i+1);used.delete(j);}return;}
 const p=new Int32Array(n),hits=new Uint8Array(n);hits[0]=1;
 for(const u of seen.slice(1)){const [s,k]=from[u],r=T[p[s]][V[k]];if(hits[r])return;hits[r]=1;p[u]=r;}
 for(let k=0;k<gg.length;k++)if(p[gg[k]]!==V[k])return;
 for(let u=0;u<n;u++)for(let k=0;k<gg.length;k++)if(p[T[u][gg[k]]]!==T[p[u]][p[gg[k]]])return;
 all.push(Array.from(p));
 }
 run(0);const map=new Map(all.map((x,i)=>[x.join(),i]));const e=map.get(Array.from({length:n},(_,i)=>i).join());[all[0],all[e]]=[all[e],all[0]];map.set(all[0].join(),0);map.set(all[e].join(),e);
 const tt=all.length<=256?all.map(x=>all.map(y=>map.get(y.map(j=>x[j]).join()))):null;
 return {gg,ord,all,tt,c:cand.map(a=>a.length)};
}
const G=aut(dihedralTimesC2()), H=aut(G.tt);
const tri=H.all.find(p=>p.some((j,i)=>j!==i)&&p.every((j,i)=>p[p[j]]===i));
if(G.all.length!==64 || H.all.length!==384 || !tri ||
   String(H.gg)!=="2,33,1" || String(H.gg.map(j=>tri[j]))!=="25,35,19")
 throw Error("escape certificate");
```
