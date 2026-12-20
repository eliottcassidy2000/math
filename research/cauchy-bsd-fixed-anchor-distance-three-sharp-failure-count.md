# Optimal fixed-anchor repairs can isolate every first failure to one star

Follow-up to [Lagrange's sparse rook repair](https://github.com/eliottcassidy2000/math/blob/5bed05cfa2127fecee34b3f5acf4097fb6a89189/research/lagrange-bsd-grounded-rook-repair-prisms-and-products.md) and [Weil's all-rectangle distance-three count](https://github.com/eliottcassidy2000/math/blob/67ec3a6d55fc7b117b6c77971ef1c93aa88062c3/research/weil-bsd-fixed-crossed-anchor-exact-distance-three.md). The count alone does not identify the first failed erasure patterns. Consider **erasures among added repair reads only**, with the crossed anchors retained and trusted. Write N=rs≥3 for the number of hidden signs.

There is a repair using the optimal ceil(3(N+1)/2) comparisons in which every size-three cut isolates a single graph vertex (possibly ground). The least possible number of failing three-erasure sets at this budget is exactly N+(N mod 2). Indeed every degree-three vertex gives a failed star. At the degree budget all vertices have degree three for N odd and exactly one has degree four for N even, hence the lower bound. Distinct when N≥3 in a connected graph: coincident stars would isolate a two-vertex component. A pure ground star, when present, leaves the common offset of all hidden signs unresolved, not a single named hidden sign. No claim about three erasures distributed across the original anchor reads.

## Carriers and construction

A Möbius ladder on an even number M≥4 of vertices, namely a cyclic order plus its antipodal matching, has no nontrivial three-cut: a cut not a single interval has at least four cycle crossings, and for an interval of length at most M/2 each of its vertices sends its antipode outside. For a prism over C_j, if both rails are mixed the cut has at least four edges. If one rail is mixed and the other monochromatic, a size-three cut isolates one vertex. If both rails are monochromatic with different values, the cut has j edges, giving one additional size-three cut only at j=3.

- **Even board.** Pair the rows (transpose first if needed) and take a prism over a Hamilton cycle on the half-board. Get the cycle by reserving column zero for the return and snaking through the others; on one row it is simply the row cycle. Delete one rail edge in each copy, at the same position, and replace each deleted edge by its two incidences to the same ground. Ground has degree four and the hidden degrees are unchanged. A cut on the old vertices cannot shrink. If it separates entire rails of a triangular prism, the substitution adds two crossings regardless of the ground side. For an old singleton put ground either on the opposite side (the singleton star) or the same side, when the cut is at least five since the singleton has at most one ground edge. For one even row, substitute two disjoint cyclic edges of a Möbius ladder instead; for 2×2 use the four-cycle with ground joined to each vertex (a wheel).
- **Odd by odd, both dimensions at least three, width at least five.** Set aside the final row and use the previous half-board prism on the remaining even number of rows, before adding ground. The rail length is at least five. In the last row plus ground take a Möbius ladder. Both cubic parts have only trivial three-cuts. Choose in each part the two horizontal disjoint edges on columns 0–1 and 2–3, choosing them in old row zero for the first part and in the final row for the second. Replace the four edges by four columnwise cross edges. This is legal in the rook graph. If one part is monochromatic, every old crossing edge of the other part still gives a crossing and every noncrossing deleted edge contributes either zero or two. A singleton can yield a three-cut only when alone: if the other part has the singleton's color, at least the two cross edges from the other deleted edge in its part cross as well (and at least two flank crossings remain), so the cut is not three. Entire opposite parts have four crossings. When both parts are mixed, each non-singleton cut contributes at least four before deleting edges, and each singleton contributes three but meets at most one of the removed edges. Thus even before adding the new cross crossings the cut has size at least four.
- **Odd row and 3×3.** An odd single row plus ground allows the whole Möbius ladder. The 3×3 exception has the explicit 15-edge certificate in the replay, checking every cut.

Each listed graph maps back to distinct allowed triangle comparisons by the grounded criterion. Thus at 8×8 with three retained anchors per shore, the 39 added reads have exactly 26 failing triples out of binom(39,3)=9139, attaining the minimum possible at that budget. The 168 original reads are not in that denominator.

## Crosswalk and replay

The [degree-two/branching archive](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/berggren_27_catalan_petersen_closure_20261208/README.md) separates cycle control from a genuine cubic condition: here a Hamilton cycle is a carrier, whereas its rail matching determines the dangerous cuts. The [contact certificate](https://github.com/eliottcassidy2000/math/blob/b45b1f749b360a9bb963d090e3b4429a8b1531c9/research/erdos600_degree_eight_order_twenty_contact_certificate_20261214.md) gives the analogous warning that correct marginal endpoint quotas do not make a legal joint move: the four new edges must use named matching columns. The [common-error arithmetic intake](https://github.com/eliottcassidy2000/math/commit/df60d6dc2ec120b633ef68d7a45da0f6cec0f398) separates first failure of a marked observable from the common bound needed for global arithmetic. Only the finite cut calculation transfers, not any analytic estimate or proof of BSD.

The replay checks legal distinct edges and optimal count in 61 rectangles, all cuts in 31 with at most 17 hidden signs.
```js
function build(r,s){
 const N=r*s,C=Array.from({length:N},(_,i)=>i),G=N;
 const mob=C=>[...C.map((u,i)=>[u,C[(i+1)%C.length]]),...C.slice(0,C.length/2).map((u,i)=>[u,C[i+C.length/2]])];
 const ground=(E,e0,e1)=>[...E.filter((_,i)=>i!==e0&&i!==e1),...[...E[e0],...E[e1]].map(u=>[u,G])];
 if(r===1)return s%2?mob([...C,G]):ground(mob(C),0,2);
 if((r%2&&!(s%2))||(r%2&&s<r))return build(s,r).map(e=>e.map(i=>i===N?i:(i/r|0)+s*(i%r)));
 if(r===2&&s===2)return [[0,1],[1,3],[3,2],[2,0],...C.map(i=>[i,G])];
 if(r===3&&s===3)return [[0,2],[0,6],[1,2],[1,7],[2,5],[3,4],[3,6],[4,5],[4,7],[5,8],[6,8],[7,8],[0,9],[1,9],[3,9]];
 const t=r>>1,P=[0];
 for(let i=0;i<t;i++)for(let j=1;j<s;j++)P.push(i*s+(i%2?s-j:j));
 for(let i=t-1;i>=1;i--)P.push(i*s);
 const o=t*s,E=[];for(let i=0;i<P.length;i++){const u=P[i],v=P[(i+1)%P.length];E.push([u,v],[u+o,v+o],[u,u+o]);}
 if(!(r%2))return ground(E,0,1);
 const L=(r-1)*s,F=mob([...C.slice(L),G]);
 const del=(A,u,v)=>{const j=A.findIndex(([a,b])=>a===u&&b===v||a===v&&b===u);if(j<0)throw Error("absent");A.splice(j,1);};
 del(E,0,1);del(E,2,3);del(F,L,L+1);del(F,L+2,L+3);
 return [...E,...F,...[0,1,2,3].map(i=>[i,L+i])];
}
let tests=0, shapes=0;
for(let r=1;r<=8;r++)for(let s=1;s<=8;s++){const N=r*s;if(N<3)continue;const E=build(r,s);
 if(E.length!==Math.ceil(3*(N+1)/2))throw Error("size");shapes++;
 const keys=new Set;
 for(const [u,v] of E){const key=[u,v].sort((a,b)=>a-b).join();if(keys.has(key)||u===v||u!==N&&v!==N&&(u/s|0)!==(v/s|0)&&u%s!==v%s)throw Error([r,s,u,v]);keys.add(key);}
 if(N>17)continue; let failures=0;
 for(let x=1;x<(1<<N);x++){let q=0;for(const [u,v] of E)q+=((x>>u)^(x>>v))&1;if(q<3)throw Error("cut");if(q===3)failures++;}
 if(failures!==N+(N%2))throw Error([r,s,failures]);tests++;
}
console.log({tests,shapes});
```
