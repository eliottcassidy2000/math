# Sharp overheads in the triangular clock metric

**PROVED.** In the [triangular graph/product ball model](https://github.com/eliottcassidy2000/math/blob/c432a87dad364cdb1f51034225e2c1f730d63447/research/nemenyi-triangular-clock-local-model-density-graph-versus-product.md), write a state as (d,v,k), with translations d∈ℤ, v∈ℤ[ζ₃] and phase k mod 6. Let M=max(|d|,h(v)), where h is the hexagonal lattice norm. Then the exact universal upper margins for word length minus M are

    phases k=0,2,4: 7;
    phases k=1,3,5: 6.

Each margin is attained. In particular the unmarked additive error bound 13 can be reduced to the sharp constant 7. The result concerns the infinite marked group metric, not ordinary-Aut halting on finite tables.

## Compact walks covering the needed moves

At height j a signed letter a contributes ±((-1)^j,ζ^j). The six heights make each fixed signed hexagonal unit available with either sign of its integer contribution; the two heights for a fixed unit differ by three. Right b moves advance height without changing translations.

A representation by a-letters can be chosen with N≤M+1 letters except for v=0, |d|=1. Here is a stronger support version: apart from that exception, the used heights occupy at most four residues, and if four are used at least one is 0 or 3.

* If h(v)≥|d| and v≠0, write a shortest representation with h steps on at most two adjacent hexagonal directions. Increase its length by one if necessary to have parity d, replacing one unit by its two neighboring units, which sum to it. If two directions were already used, one of the replacements is the other direction. Now there are at most three consecutive directions. Assign integer signs by taking as many positives as needed from the direction blocks in order. At most one direction is split between signs. Thus at most four residues are used; in the four-residue case three distinct direction pairs modulo opposite direction are represented, including the pair {0,3}.
* If |d|>h(v)>0, all integer signs can be set to the sign of d. If necessary use the preceding one-step correction, then pad with cancelling pairs on one direction already present. The padding introduces at most one new height. Four distinct heights again require three opposite-direction pairs.
* If v=0 and |d|≥2, use cancelling pairs for even |d|, or a three-step zero triangle plus such pairs for odd |d|. Take all integer signs the same. Choose the padding direction from the triangle in the odd case. The same support statement holds. For v=d=0 no a-letter is needed.

For even k all six heights can be visited in six b-steps: a full circuit for k=0, or five steps in one direction and one reverse step for k=2,4. For k=1,5 five steps in the appropriate direction suffice to visit all heights. For k=3 the four five-step walks visiting, respectively, the consecutive height intervals [−3,1], [−4,0], [−1,3], [0,4] omit respectively residues 2,1,4,5. In the support version above at least one of these residues is unused, so one five-step walk suffices. Insert all a-letters at the visited heights to realize the translation. In the exceptional case v=0, |d|=1, use the three signed steps at heights 0,1,2 or 0,−1,−2, whose triangular parts sum to zero and whose integer parts sum to ±1. The required final phase can be reached by a b-walk visiting one such triple in at most four steps, so this case does not exceed either claimed margin.

## Exact finite replay and an open counting pattern

The witnesses (d,x,z,k;length), with v=x+zζ, are
    (−1,2,0,0;9), (−1,0,−2,1;8), (1,0,−4,2;11),
    (0,3,3,3;9), (1,4,4,4;11), (−1,2,2,5;8).
Their exact distances are certified by the BFS below. The same code verifies, for every 12≤R≤48, the identity
    3|B_H(R)| = 108R³−1418R²+7482R−14590+4·1_(3 divides R).
This is a **finite-exact** census; the apparent period-three formula beyond this range is left open. The sharp additive margin alone does not establish its second coefficient.

```js
const R=48,W=2*R+1,N=6*W**3;
const dist=new Uint8Array(N), Q=new Uint32Array(N);
const a=[6*(W*W+W),6*(-W*W+1),6*(W*W-W-1),
         6*(-W*W+W),6*(W*W+1),6*(-W*W-W-1)];
const code=(d,x,z,k)=>6*((d+R)*W*W+(x+R)*W+z+R)+k;
let head=0,tail=0;
function put(i,t){if(!dist[i]){dist[i]=t+1;Q[tail++]=i;}}
put(code(0,0,0,0),0);
for(let t=1;t<=R;t++){
 const last=tail;
 while(head<last){
  const i=Q[head++],k=i%6;
  put(i+a[k],t);put(i-a[k],t);
  put(i+(k===5?-5:1),t);put(i+(k===0?5:-1),t);
 }
 if(t>=12 && 3*tail!==108*t**3-1418*t*t+7482*t-14590+4*+(t%3===0))
  throw Error("ball count: "+t);
}
for(const [d,x,z,k,w] of [[-1,2,0,0,9],[-1,0,-2,1,8],[1,0,-4,2,11],
                        [0,3,3,3,9],[1,4,4,4,11],[-1,2,2,5,8]])
 if(dist[code(d,x,z,k)]!==w+1)throw Error("distance witness");
```

Every transition before depth R stays in the coordinate window, since each of d,x,z changes by at most one per letter. Thus the indexing is a finite exact breadth-first replay of the infinite ball, not an approximation by a toroidal quotient.
