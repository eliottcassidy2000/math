# Ternary Cayley palettes: six-state hexagon and signed Fourier glue

December 12, 2026. Two exact dictionaries for the ternary Cayley subclass of Erdős #151. The first assumes a fixed usable single phase; the second has no periodicity assumption but describes the real affine exact-one relaxation, not its Boolean solutions.

## 1. All palettes for one fixed character

Let V be an elementary abelian 3-group and D the selected unoriented directions, no repeats. Fix a linear h:V→F3 nonzero on D, and orient each representative s so h(s)=1. A palette invariant under ker h gives a three-bit word for each directed start phase of x→x+s (each unoriented edge has one such start). The pure line forces a nonempty proper red-phase subset of {0,1,2}. These six subsets, connected by strict inclusion, form C6: adjacent means a singleton is contained in a doubleton.

A mixed triple is precisely three distinct reoriented directions with s+t+u=0. In fact any signed relation among the reoriented three has all signs equal, by applying h. All six permutations of the directions across the three start phases occur in translated triangles. Thus a mixed triple is legal iff its three red-phase sets and their three complements both have no system of distinct representatives. Equivalently, the triple uses at most two words, and if there are two, they are adjacent on C6:
- For three singleton words, the complement fails to have a system of distinct representatives iff all singleton indices agree (Hall's condition); then the red family fails too. Three doubletons are symmetric.
- For two singletons and one doubleton, if the singleton indices are different the blue family always has a system of distinct representatives: assign the doubleton's missing index to its blue singleton, then choose distinct remaining indices for the two other blue sets. For equal singleton indices i, the red family has no system of distinct representatives and the blue family has none iff i belongs to the red doubleton. Complement handles the remaining weight pattern.

Consequently the entire palette is exactly a graph homomorphism from the simple graph of direction pairs sharing a mixed triangle to the reflexive hexagon. Pairwise compatibility suffices because the nonloop hexagon is triangle-free.

Write d(s) for number of mixed triples containing s, and b(s)=1 for a doubleton and 0 otherwise. Each pure direction contributes |V|/3 two-red triangles when b=1. A mixed triple with e doubletons has two-red count 2e|V|/3: the six assignments have total red incidence 6+2e and hence precisely 2e doubled assignments. Each assignment occurs |V|/3 times, since permutations across start phases label every physical triangle once, with start vertex fixed to phase zero. Thus the full palette polynomial is the reflexive-hexagon homomorphism sum with exponent sum_s(1+2d(s))b(s), in units |V|/3. The exact-one palettes for this fixed kernel number 3^c, where c is the number of direction-graph components including isolates.

If the incidence hypergraph of directions and mixed triples is a forest with t triple nodes and c connected components, the number of legal palettes for the fixed phase is 6^c 7^t. Indeed a fixed old word gives 3 choices for a third word if the second word equals it, 2 if it is an adjacent word, and 0 otherwise. The two-port transfer matrix is 3I+2A(C6). A loose cycle of length l≥3 with a private leaf-direction per triple therefore has trace 7^l+2·5^l+2+(-1)^l. The local claim was checked on all 216 word triples, 42 legal.

## 2. No phase assumption: Fourier diagonalization for tight triangles

Now allow real edge weights f_s(x) indexed by the midpoint x of the edge with ends x±s. The pure lines say f_s(x)+f_s(x+s)+f_s(x−s)=1, giving DC 1/3 and excluding a Fourier coefficient a_s(h) whenever h(s)=0 and h≠0.

Fix h≠0 and remove those killed directions. For each mixed triple choose signs so s+t+u=0. Starting at x and traversing s,t,u, its edge midpoints are x−s, x+s−t, x+u. The six orders impose:
- If all three survive, their h-values in the signed relation are all equal and nonzero. The three midpoint phases are all distinct. Comparing permutations forces a_s=a_t=a_u, and the sum of the three roots of unity makes these equalities sufficient.
- If exactly two survive, their h-values are opposite and their two midpoint phases agree in every order. The sole condition is a_i=−a_j.
- Zero survivors imposes no requirement, and exactly one survivor is impossible.

This is an exact signed graph: positive edges for an all-live triple, a negative edge between two survivors for a double survivor. An isolated live vertex counts as a component. Every signed-balanced component contributes one complex scalar at h; a negative signed cycle forces every coefficient of its component to vanish. Pair opposite h by conjugation. Thus the real affine dimension is the sum, over all labeled nonzero h, of the numbers of balanced components.

For the eight-direction connected example (1,3,4,9,10,27,30,37 in ternary encoding), the four mixed triples are (1,3,4), (1,9,10), (3,27,30), (10,27,37). The affine dimension is 72, compared with 648 physical edge weights. This is a linear reduction for the pre-existing Boolean exact-cover obstruction, not a new Boolean closure and not an improvement to the 218–225 bound. The mode graph also tells what to retain when adding sparse defects: each former equality or sign reversal becomes a prescribed Fourier difference, so that sums around signed cycles are exact consistency constraints.

```js
function signs(S,k){
const N=3**k, v=x=>Array.from({length:k},(_,j)=>Math.floor(x/3**j)%3);
const mod=x=>(x%3+3)%3, V=Array.from({length:N},(_,x)=>v(x));
const id=a=>a.reduce((s,x,j)=>s+mod(x)*3**j,0), dot=(a,b)=>mod(V[a].reduce((s,x,j)=>s+x*V[b][j],0));
const triples=[];
for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++)for(let l=j+1;l<S.length;l++){
 if([1,2].some(b=>[1,2].some(c=>id(V[S[i]].map((x,t)=>x+b*V[S[j]][t]+c*V[S[l]][t]))===0)))triples.push([i,j,l]);}
const modes=S.map(()=>[]);let dims=0;
for(let h=1;h<N;h++){
 const E=S.map(()=>[]),active=S.map(s=>dot(s,h)!==0);
 for(const T of triples){const B=T.filter(i=>active[i]);const sig=B.length===2?-1:1;
 for(let i=1;i<B.length;i++){E[B[0]].push([B[i],sig]);E[B[i]].push([B[0],sig]);}}
 const marks=S.map(()=>0);
 for(let i=0;i<S.length;i++)if(active[i]&&!marks[i]){
  const C=[i];marks[i]=1;let ok=true;
  for(let j=0;j<C.length;j++)for(const [b,s] of E[C[j]]){const z=marks[C[j]]*s;
    if(!marks[b]){marks[b]=z;C.push(b);}else if(marks[b]!==z)ok=false;}
  if(ok){dims++;for(const j of C)modes[j].push(h);}
 }
}
return {triples:triples.map(t=>t.map(i=>S[i])),dims,modes};
}
const x=signs([1,3,4,9,10,27,30,37],4);
if(x.dims!==72)throw Error("dimension");
console.log(x.triples,x.dims,x.modes.map(z=>z.length));
```
