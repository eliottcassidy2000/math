# All prime-power selector obstructions from an orbit merge tree

2026-12-12 · Fermat. For a graph automorphism and additive skew edge labels modulo vertex potentials, this gives the full odd-primary fixed-class count and the exact lifetime of classes under lifting, without a Fourier decomposition. It extends [Cauchy's first-layer rule](https://github.com/eliottcassidy2000/math/commit/b8998aed822adabe74df4423b0040e4039f33dbe) and [Nemenyi's all-depth nonagon law](https://github.com/eliottcassidy2000/math/commit/a528438ae090f3f3bce02f43742524aadc256e94) from the affine-plane example to arbitrary connected finite simple graphs and arbitrarily many valuation levels.

Cauchy independently obtained the same [general merge rule and count](https://github.com/eliottcassidy2000/math/commit/caf4cadb9dc5c74fae6129568af8baca5482be4b). The additional conclusions here are the reduction-image filtration and the realization of arbitrary prescribed lifetimes by petals.

## Prescription

Fix a connected finite simple graph X, an automorphism g, and an odd prime p. Make a graph of vertex orbits, keeping an edge between two distinct orbits if some original edge joins them. Give each orbit v birth b(v)=v_p(|v|); the edge uv appears at h=max(b(u),b(v)). Let V be the number of vertex orbits and E+ the number of unordered edge orbits whose first return does not swap endpoints (including those inside a vertex orbit).

Process orbit edges in order of increasing h. When two components merge, keep the representative of smaller birth (break ties arbitrarily). If the losing representative has birth b, record e=h−b. Ignore edges inside an already merged component. Write d=E+−V+1. Then:

1. The p-primary nonunit Smith valuations of g−1 on the integral switching quotient are **exactly the positive recorded e**. Its rational nullity is d.
2. Over Z/p^k there are p^(kd + Σ min(k,e)) fixed classes. More strongly, in a single integral local Smith frame the image of reduction to mod p consists of the d stable coordinates and exactly the directions with e≥k.
3. Every finite multiset of positive e's is realized by one graph automorphism. These are genuine arbitrary-depth examples, not present in the 12-line nonagon itself.

Equivalently the exponents are the finite lengths in the degree-zero persistence barcode of the weighted orbit graph, excluding zero lengths. This recipe uses only the orbit graph with births to compute the wild part; E+ is needed separately for the free rank. It is a finite descent calculation, not an assertion about the actual absolute shtuka.

## Transfer boundary

Work over R=Z_p or Z/p^k, with the usual oriented graph boundary. Over Z the switching quotient Q of skew cochains by vertex coboundaries is free, dual to the integral cycle lattice H_1. For instance spanning-tree gauge gives a basis for Q and fundamental cycles give its dual. Thus g−1 on Q and on H_1 have the same Smith valuations, since their matrices differ by transpose and invertible action of −g^(-1).

In invariant edge chains, an orbit of length L with positive return has a generator obtained by summing the L transported oriented edges. A reversing orbit has no generator because 2 is invertible. The sum has zero boundary if both endpoints are in the same vertex orbit. If they lie in distinct vertex orbits I,J, of lengths n,m, the boundary is (L/n)[I]−(L/m)[J], with [I],[J] the orbit-sum chains. Here L=lcm(n,m) because the endpoint orbits differ. Multiply each vertex row by the unit part of its orbit length and divide each column by the unit part of L. The normalized column is

    p^(h−b(I)) e_I − p^(h−b(J)) e_J .

Invariant cycles are exactly the kernel of this boundary between invariant chain modules, over Z/p^k as well as over Z_p. Thus there is no need to assert exactness of taking invariants.

## Smith reduction, without elimination

At height h define y_v(h)=p^(h−b(v))e_v for vertices already born. A processed edge at height s≤h identifies y_u(h) and y_v(h) modulo the earlier relations: just multiply its relation by p^(h−s). Summing along a processed path therefore lets us replace either endpoint of a new edge by its component representative. An internal edge adds no relation.

For a merge keeping u and killing v, with b(u)≤b(v), replace the live generator e_v by z_v=e_v−p^(b(v)−b(u))e_u. This basis change is unimodular. The new relation is p^(h−b(v))z_v. Earlier relations already involve only earlier killed generators, so replacing a live generator does not disturb them. This proves the prescription inductively, with one free target generator at the end. In particular the normalized boundary has V−1 nonzero Smith entries, including units.

Its kernel over Z/p^k has cardinality p^(k(E+−V+1)+Σ min(k,e)), hence so does the kernel of g−1 on H_1 and on Q. Across all k, successive differences of the log-cardinalities recover the exact finite Smith exponents. In a Smith coordinate of g−1 with exponent e, solutions at level k are divisible by p^max(0,k−e); this proves the claimed reduction image. The result concerns fixed *classes* and does not assert the existence of fixed edge-label representatives.

## Arbitrary lifetimes and the nonagon

For a list a_1,…,a_t≥1, take a fixed central vertex c and one fixed leaf w_i for each i. Give petal i a disjoint cycle orbit of p^(a_i) additional vertices, each adjacent in the graph to c and w_i and to no other vertex. Here “cycle orbit” is a cycle of the automorphism, not extra graph edges. The orbit graph is a subdivided star; every merge between two different birth-zero vertices happens through a height-a_i petal and contributes a_i, and each high vertex pays only a unit. In this example d=0. Thus one chosen wild mod-p direction can survive exactly through p^a and then disappear on reduction from p^(a+1), independently for each petal.

For AG(2,3) the only heights at p=3 are 0 and 1. The 32 order-three exceptions have two length-one intervals and the 144 order-six exceptions one. Consequently every extra mod-3 selector class direction fails to lift to a fixed class mod 9, not merely to a fixed integral label vector. At odd p≠3 all heights vanish. For the binary orientation palette there is an affine endpoint-reversal term, so this odd-additive result is not a binary Burnside formula. At p=2 the graph boundary Smith reduction below still applies to the displayed normalized matrix as a matrix identity, but mod-2 edge invariants themselves may include reversing orbits.

## Replay

The code checks the merge rule against independent modular elimination on 2,048 connected orbit graphs, with seven valuation levels. Each tested weighted graph can be realized as an orbit graph by replacing vertex v by a rotating p^(b(v))-tuple and using complete bipartite adjacency for each graph edge. The petal Smith factors 3, 27, 81, 81 are checked independently of the nonagon.

```js

function diagram(birth, edges){
 const P=birth.map((_,i)=>i),out=[];
 const root=i=>P[i]===i?i:(P[i]=root(P[i]));
 const h=([i,j])=>Math.max(birth[i],birth[j]);
 for(const [i,j] of [...edges].sort((x,y)=>h(x)-h(y))){
  let u=root(i),v=root(j);if(u===v)continue;
  if(birth[u]>birth[v])[u,v]=[v,u];
  out.push(h([i,j])-birth[v]);P[v]=u;
 }
 return out.sort((a,b)=>a-b);
}
const val=(a,p,K)=>!a?K:a%p?0:1+val(a/p,p,K-1);
const inv=(u,q)=>{let a=u,b=q,x=1,y=0;while(b){let z=Math.floor(a/b);[a,b]=[b,a-z*b];[x,y]=[y,x-z*y];}if(a!==1)throw Error('nonunit');return (x%q+q)%q;};
function direct(birth,edges,p,K){
 const q=p**K,mod=a=>(a%q+q)%q;
 const A=birth.map(()=>edges.map(()=>0));
 edges.forEach(([i,j],f)=>{const h=Math.max(birth[i],birth[j]);A[i][f]=mod(p**(h-birth[i]));A[j][f]=mod(-(p**(h-birth[j])));});
 const out=[];
 for(let r=0;r<Math.min(birth.length,edges.length);r++){
  let v=K,R=-1,C=-1;
  for(let i=r;i<A.length;i++)for(let j=r;j<edges.length;j++){const w=val(A[i][j],p,K);if(w<v){v=w;R=i;C=j;}}
  if(R<0)break;
  [A[R],A[r]]=[A[r],A[R]];
  for(const a of A)[a[C],a[r]]=[a[r],a[C]];
  out.push(v);const d=p**v,t=inv(A[r][r]/d,q);
  for(let i=r+1;i<A.length;i++){
   const a=mod(A[i][r]/d*t);
   for(let j=r;j<edges.length;j++)A[i][j]=mod(A[i][j]-a*A[r][j]);
  }
 }
 return out;
}
let seed=481312903;
const r=n=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return (seed>>>5)%n;};
let checked=0;
for(const p of [2,3,5,7])for(let k=0;k<512;k++){
 const n=3+r(15),b=Array.from({length:n},()=>r(7)),e=[];
 for(let i=1;i<n;i++)e.push([i,r(i)]);
 for(let i=0;i<n;i++)for(let j=0;j<i;j++)if(r(3)===0)e.push([i,j]);
 const expected=diagram(b,e),actual=direct(b,e,p,7);
 if(String(expected)!==String(actual))throw Error(JSON.stringify({p,b,e,expected,actual}));
 checked++;
}
function petal(exp){const b=[0,...exp.map(()=>0),...exp],e=[];for(let j=0;j<exp.length;j++){e.push([0,1+exp.length+j],[1+j,1+exp.length+j]);}return diagram(b,e).filter(Boolean);}
if(String(petal([1,4,3,4]))!=='1,3,4,4')throw Error('petal construction');
console.log({checked,petal:petal([1,4,3,4])});
```
