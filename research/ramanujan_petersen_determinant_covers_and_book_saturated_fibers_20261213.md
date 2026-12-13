# Petersen determinant transport and a book-saturated fifteen

This starts from the [first25 spread and residue-ready returns](../05-knowledge/results/first25_spread_target_returns_20261116/README.md), the [F4 triality atlas](../05-knowledge/results/petersen_f4_triality_ogg_torsion_simple_group_alphabets_20261208.md), the [Petersen / Ogg / geometric 5-torsion atlas](../05-knowledge/results/petersen_torsion_ogg_prime_roles_20261208/README.md), and the [odd return calculation](ramanujan_odd_pole_dyadic_fringe_petersen_ternary_transport_20261213.md). On the problem side compare [Euler's marked trap registers](https://github.com/eliottcassidy2000/each-problem/blob/main/erdos-600/petersen-charts-k33-overlap-register.md) and the [degree-two paid contact obstruction](erdos600_degree_two_pair_contacts_except_sealed_quadrangles_20261213.md). The new bridge is physical adjacency all the way to codegree, not a matching total of fifteen. The q=4 result is a host test, not an extremal bound for [Erdős #600](https://www.erdosproblems.com/600).

## 1. Determinant equals physical carrying

In the archived A5≅SL2(F4) identification, Petersen edge marks are nonzero vectors, grouped by their five omitted labels into the five projective lines. On ordered pairs with distinct lines, the determinant is a complete SL2 orbit invariant (match ordered bases). There are three nonzero determinant values, with 60 ordered pairs of each, and the physical line graph has exactly 60 ordered adjacent pairs, all with distinct omitted labels. Physical adjacency is A5-invariant and hence is exactly one determinant value. Rescale every vector by a common scalar to normalize this value to 1 (squaring permutes F4*). This proves the actual adjacency dictionary.

For any even prime power q use the same determinant-1 graph G(q) on the nonzero vectors of F_q^2. For representatives v_i of the projective lines and scalars a_i≠0, the lift of step i→j is
```
a_j = 1/(det(v_i,v_j) a_i).
```
It is one matching between each pair of fibers. An odd closed walk acts as a↦c/a; there is exactly one fixed sheet, because squaring is bijective. A simple odd m-cycle lifts to one m-cycle and (q−2)/2 cycles of length 2m. An even closed walk acts by a↦ca, and a simple even m-cycle lifts to (q−1)/ord(c) cycles of length m·ord(c). For a quadrilateral in cyclic order 0,1,2,3, the scale is d01·d23/(d12·d30). Thus the scale is a cross-ratio coordinate, unchanged by rescaling representatives. With successive points ∞,0,1,t and representatives (1,0),(x,1), it is 1+t. Every nonidentity multiplier occurs, including generators, so there are even quadrilaterals with a connected lift of length 4(q−1) for every q≥4. The same graph forbids a connected lift of a simple odd base cycle at every q≥4. At q=4 these are the earlier 12-cycle and 5+10.

## 2. An exact cap-one completion and cap-two insertion test

Any two vertices on different fibers have one common neighbor: the two determinant equations with right side 1 have a unique solution. Vertices on the same fiber have none. In particular each physical edge is in exactly one triangle, the third vertex being the sum of its endpoints. No between-fiber nonedge can be added while preserving cap one: it puts a second triangle on two old edges. Conversely **all cap-one supergraphs with every edge in a triangle** are obtained by placing arbitrary graphs of the same kind inside each fiber, because the physical part is a matching between fibers and no mixed triangle can then arise. This is an exact product description of old-edge-preserving completions, with no claim about arbitrary cap-one graphs on the same order.

Denote the completed graph inside line X by H_X. Identify the coordinates of two fibers X,Y by their unique physical matching. For a cross nonedge X_iY_j (i≠j) there is one common neighbor off the two fibers. Its only possible further common neighbors are X_j if ij∈H_X and Y_i if ij∈H_Y in the matching coordinates. Therefore the completed graph gives the exact codegree
```
1 + [ij in H_X] + [ij in pulled-back H_Y].
```
In a cap-one host with every edge in a triangle a single nonedge with codegree 1 or 2 is always a legal cap-two insertion: each old affected edge gets just one extra page, and the new edge is in all its original wedges. Hence for a pair of fibers of size s=q−1 the number of legal single cross insertions is exactly s(s−1)−2|E(H_X)∩E(H_Y pulled back)|. This tests an actual matching of labels, not just two fiber edge totals. For q≥8, H_X cannot be complete at cap one, so each pair has a legal insertion. A bank of many simultaneous insertions requires further collision checks; neither the formula nor the existence statement controls all extremizers in #600.

At q=4, complete all five fibers as triangles. There are 30 physical edges plus 15 fiber edges, all in exactly one triangle. Every one of the 60 cross nonedges has codegree **three**. Thus the 45-edge graph is inclusion-maximal even among cap-two supergraphs; no graph containing it properly can meet cap two. This is a literal Petersen-host obstruction to single-edge additions, not a claim of extremality. It is also the unique such host without legal cross insertions among the 32 old-edge-preserving cap-one completions (a three-vertex fiber is empty or a triangle).

## 3. Why this comparison belongs in the archive map

The first-25 atlas puts 3 in the Fi22 packet and 19 in the Baby-only layer relative to Fi22; 101 is the first prime beyond the bank and is the first prime square-sum neighbor of 43 (sum 144). Ogg's 15 and Mazur's 15 are not alternative coordinate sets for the determinant graph. The same fifteen Petersen marks admit geometric E[5] pair readings, whereas the Ogg and Mazur partitions are not invariant under the threefold scalar action: they are independent arithmetic observers with incompatible class sizes. The transfer tested here is instead physical matching ↔ determinant ↔ book insertion. Hardy's [square-sum palette check](hardy_graceful_three_square_palette_20261213.md) supplies another distinct locality warning: the two-sum forest cannot be completed at n=19 because adding the compulsory extreme edge closes a five-cycle. Neither occurrence of 19 implies the other. For future graph repair, distinguish a saturated host with no feasible single move from an extremizer needing an asymptotic gain; a deletion-and-insertion move can access graphs outside this completion poset.

## Replay

```js
let checks=0; const ok=(x,s)=>{if(!x)throw Error(s);checks++};
for(const [q,poly] of [[4,7],[8,11],[16,19]]){
 const mul=(a,b)=>{let r=0;for(;b;b>>=1){if(b&1)r^=a;a<<=1;if(a&q)a^=poly;}return r;};
 const inv=a=>{let b=1;while(mul(a,b)!==1)b++;return b};
 const det=(u,v)=>mul(u[0],v[1])^mul(u[1],v[0]);
 const P=[[1,0],...Array.from({length:q},(_,j)=>[j,1])],V=P.flatMap(p=>Array.from({length:q-1},(_,j)=>p.map(i=>mul(i,j+1))));
 const f=i=>Math.floor(i/(q-1)), key=(u,v)=>u<v?u+":"+v:v+":"+u, physically=(i,j)=>det(V[i],V[j])===1;
 const w=(i,Y)=>{let t=Y*(q-1);while(!physically(i,t))t++;return t};
 for(let i=0;i<V.length;i++){
  ok(V.filter((_,j)=>physically(i,j)).length===q,"degree");
  for(let j=i+1;j<V.length;j++){
   let c=V.filter((_,k)=>physically(i,k)&&physically(j,k)).length;ok(c===+(f(i)!==f(j)),"all pair codegrees");
  }
 }
 for(let X=0;X<P.length;X++)for(let Y=X+1;Y<P.length;Y++)for(let Z=Y+1;Z<P.length;Z++){
  let out=Array.from({length:q-1},(_,j)=>X*(q-1)+j).map(i=>w(w(w(i,Y),Z),X));
  ok(out.filter((i,j)=>i===X*(q-1)+j).length===1,"unique fixed point");
 }
 for(let t=2;t<q;t++){
  let v=[0,1,2,t+1],a=1;
  for(let j=0;j<4;j++)a=inv(mul(a,det(P[v[j]],P[v[(j+1)%4]])));
  ok(a===(1^t),"four-cycle cross ratio");
 }
 if(q!==4)continue;
 const pairs=Array.from({length:V.length},(_,i)=>Array.from({length:V.length-i-1},(_,j)=>[i,i+j+1])).flat();
 for(let mask=0;mask<32;mask++){
  const A=(i,j)=>i!==j&&(f(i)===f(j)?((mask>>f(i))&1)===1:physically(i,j));
  for(const [i,j] of pairs){
   const c=V.filter((_,k)=>A(i,k)&&A(j,k)).length;
   if(A(i,j))ok(c===1,"cap one");
   else if(f(i)===f(j))ok(c===0,"same fiber missing");
   else ok(c===1+((mask>>f(i))&1)+((mask>>f(j))&1),"extra pages");
  }
 }
}
console.log(checks);
```
