# Even paths of cube ports: exact erasure law on the retained spine

The [three-fragment policy](https://github.com/eliottcassidy2000/math/blob/6b8579652807a2c9d6c6eef1c3c521cc45a0c71b/research/euler-gilbreath-three-cube-port-erasure-policy.md) and [matched-link calculation](https://github.com/eliottcassidy2000/math/blob/a454058d480fa6d7b839ce49ca59fe6f34ce726c/research/gilbreath-matched-cube-port-dumbbells-erasure-profile.md) can be combined by marking the two boundary ports of each even path. This gives an exact result on the retained spine and raises the connected prism lower bound again.

Keep a vertex-disjoint cover of the skeleton by c **even paths** on a total of m cube fragments, ignoring links outside the paths. For budgets
```
3m−c ≤ e ≤ 6m−c
```
the exact pair guarantee on this restricted graph is **ceil((9m−c−e)/3)**. In the planar cubic prism construction one can keep a Hamilton path (follow one rim, cross one rung, reverse the other rim). With e=7m/2 this gives **ceil((11m−2)/6)** pairs, compared with the previous lower bound ceil(31m/18) when the rims split into triples. The full connected upper bound 2m is not changed. For the 56-site construction (m=8) the full connected guarantee is now either 15 or 16.

## A scalar score with marked boundary conditions

For an available pair graph, consider the worst-case score 3s+z, where s is the number of successful pair probes and z the number of erased pair probes. Do not tell the observer an erasure budget. At a probe of uv, the adversary chooses either an acceptance, paying 3 and removing u,v, or an erasure, paying 1 and removing only that edge. The empty graph scores zero. This minimax is additive on vertex-disjoint pieces: the player can play optimal policies in sequence, and the adversary can use an optimal response policy in each piece whatever the interleaving. A score guarantee W gives the pair guarantee ceil((W−e)/3) when at most e erasures are allowed.

A two-fragment block has exact score **17−a−b** when a,b indicate whether the left and right *outward* ports are already gone (these are distinct from the ports used by the middle link). The four values 17,16,16,15 follow from the scalar minimax replay below. They are marked endpoint values, not inferred from a total occupancy.

For an even path of length n, the corresponding lower score is **9n−1−a−b**. Induct by splitting it into two even paths and probing their joining edge first. If erased, the two smaller path scores sum to at least 9n−2−a−b, and the erasure adds 1. If successful, it removes one outward port of each half, lowering their sum by 2, but adds 3. Thus both outcomes give the same guarantee. Distinct ports at every interior fragment make the branch conditions literal. Summing over c paths gives 9m−c, using a policy independent of the allocation.

## Sharpness on the restricted paths

Split each even path into adjacent two-fragment blocks, let g=m/2, and erase the g−c links between the blocks whenever probed. The [exact two-block profile](https://github.com/eliottcassidy2000/math/blob/a454058d480fa6d7b839ce49ca59fe6f34ce726c/research/gilbreath-matched-cube-port-dumbbells-erasure-profile.md) gives at most 4 pairs with a budget of 5, at most 3 with 8, and at most 2 with 11. Start every block at budget 5. The remaining budget can buy floor((e−6g+c)/3) further losses, between zero and 2g in the stated range. It can assign either zero, one, or two additional losses per block using these three hard budgets, yielding at most
```
4g − floor((e−6g+c)/3) = ceil((9m−c−e)/3).
```
Adaptive interleaving does not affect the assigned local adversaries. The cuts are charged even if not queried, so this never underestimates available erasures. This is why the restriction is now solved exactly rather than bounded only by a local average.

## Exact replay of the four marked base scores

The code discards no connected nonempty piece. Its component step partitions the *edge* mask by incidence; isolated vertices contribute zero to the pair score. It then applies exactly the min/max recurrence of the scalar game.

```js
const out=(()=>{function run(n){
const E=[];for(let g=0;g<n;g++)for(let a=1;a<8;a++)for(let b=a+1;b<8;b++)if([1,2,4].includes(a^b))E.push((1n<<BigInt(7*g+a-1))|(1n<<BigInt(7*g+b-1)));
const marks=[];for(let g=0;g<n-1;g++){let w=(1n<<BigInt(7*g))|(1n<<BigInt(7*(g+1)+1));marks.push(E.length);E.push(w);}
const X=E.map(w=>E.reduce((s,v,j)=>s|(v&w?1n<<BigInt(j):0n),0n)),H=E.map((_,i)=>1n<<BigInt(i)),full=(1n<<BigInt(E.length))-1n;
const M=new Map;
function val(A){if(!A)return 0;if(M.has(A))return M.get(A);
let C=A&-A;
for(let D=C;D;){const h=D&-D,j=h.toString(2).length-1;D^=h;const R=(A&X[j])&~C;C|=R;D|=R;}
if(C!==A){const r=val(C)+val(A^C);M.set(A,r);return r;}
let best=0;for(let D=A;D;D&=D-1n){const h=D&-D,j=h.toString(2).length-1;let r=1+val(A^h);if(r<=best)continue;r=Math.min(r,3+val(A&~X[j]));best=Math.max(best,r);}M.set(A,best);return best;}
const del=(A,V)=>A&E.reduce((z,w,j)=>z|(!(w&V)?H[j]:0n),0n);
let out=[];for(let i=0;i<2;i++)for(let j=0;j<2;j++)out.push([i,j,val(del(full,(i?2n:0n)|(j?1n<<BigInt(7*(n-1)):0n)))]);
return {n,out,states:M.size};}
return [run(1),run(2)];})();
if(JSON.stringify(out[1].out)!=="[[0,0,17],[0,1,16],[1,0,16],[1,1,15]]")throw Error(JSON.stringify(out));
console.log(out);
```

Archive transfers: [multiclock phase cuts](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) suggest retaining the boundary operation at the actual join; [the one-digit Smith defect on a residue tree](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) suggests charging one slot separately for each child; [the marked Collatz dyadic rung fibers](https://github.com/eliottcassidy2000/math/commit/002fabd78610fec5e7a7e48458506d28a7e81891) suggest distinguishing the two boundary marks rather than assuming a shared scalar count transports. Observer model only, not a larger consecutive-prime realization.
