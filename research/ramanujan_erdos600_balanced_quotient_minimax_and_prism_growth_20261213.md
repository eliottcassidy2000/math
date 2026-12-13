# A sharp quotient-game certificate for same-order book repairs

The [exact per-page factorization](https://github.com/eliottcassidy2000/math/blob/7ac3115b6c85b0f09737ebe43566a362321d5c81/research/ramanujan_erdos600_thin_triangle_fibre_product_20261213.md) fixes all vertex multiplicities but does not choose them. The [balanced nine-cell lift](https://github.com/eliottcassidy2000/abstract-structures/blob/311277b4f29f3dcb801893c150830f674981fb38/abstract-concepts/erdos600-balanced-two-colouring-clone-gain.md) chooses them using one special quotient. In fact any marked quotient gives an exact finite minimax criterion. This concerns shared widths, complementing the [Catalan congruence obstruction](https://github.com/eliottcassidy2000/math/commit/c35c3442513f629b848578fd4dc0747d0bc742e5), which prices a different shared-width menu.

## Exact quotient game

Let G have each edge in exactly one triangle. Let Q be a finite simple graph with q vertices and some triangles, and suppose G admits a graph homomorphism to Q with all color classes of equal size. We need not assume Q itself is one-page for this theorem. A color-uniform schedule w assigns nonnegative integer sizes to Q's vertices with sum q. Replacing an old vertex v by w(color(v)) independent copies preserves the total order. Use only contacts over actual old edges. Let F_r(a,b,c) denote the max edge count in a tripartite chart of those class sizes, with each edge incident to one through r pages. For an old triangle mapped to the quotient triangle T the maximum contribution is F_r(w|T). These maxima are simultaneously attainable because a new edge projects to one old edge and hence has all its pages in the unique old chart for that edge. If source triangles were cyclically oriented, the arrows lift.

The largest factor R_Q that every G with this balance can guarantee by a color-uniform w is exactly
```
3R_Q = max over distributions π on schedules w of
       min over quotient triangles T of E_π F_r(w|T).
```
For a fixed graph the pushforward of uniform old triangles is a probability vector t on quotient triangles. Its best score per old triangle is max_w sum_T t_T F_r(w|T). Finite minimax gives the displayed value as the least such best score. This worst-case comparison is sharp **within the menu**, not just a relaxation: every rational triangle-load vector is realized by a disjoint union of the selected tagged old triangles, plus isolated vertices padding each color class to the same largest size. Approximate a minimizing vector by rational ones (or take a rational minimizer). Thus an improvement cannot be guaranteed on all balanced preimages without changing the quotient or the allowed repair menu.

If Q is triangle-transitive, this simplifies to
```
R_Q = max_w sum over T F_r(w|T) / (3 number of triangles of Q).
```
Average the best schedule over its automorphism orbit for the lower bound; uniform triangle load supplies the reverse bound. If Q is itself one-page, the numerator is the best edge count of a projected cap-r graph backed by Q at order q. The formula does not rely on G being regular or the old triangle loads being even.

For an imperfect label map, let d be the number of old edges retired by deleting whole pages with any mapped nonedge or equality. Let δ=n−q min_c |class_c|. Trim every class down to that minimum, also deleting whole pages meeting removed vertices. At most 3Δδ/2 further edges are lost because every old edge has one page and each victim is incident to at most Δ/2 pages. The lift and isolated padding give at least R_Q(m−d−3Δδ/2) edges at the original order. This bound gives an explicit admissible defect budget. It does not force any such map in an extremizer.

## A connected template with an unbounded certificate

Let Q_N be the line graph of the cubic prism C_N square K₂, N≥4. The prism is triangle-free and vertex-transitive. Its line graph has 3N vertices, exactly 2N page triangles, every edge in one page, and a transitive action on page triangles: the three incident edges at each prism vertex give its chart. This is a different use of the prism from the [archived two-rail repairs](https://github.com/eliottcassidy2000/math/blob/1b02fda048cbaf37d7ec3c4db32c294388ac8670/research/ramanujan_erdos600_two_rail_cyclic_prism_and_exact_exterior_matching_20261213.md), which improve a physical patch only under external guards.

Put width N on the three vertices of one page of Q_N, zero on the rest. Set d₀=floor(log₃ N), and A={sum of d₀ base-three digits each in {0,1}}. On three classes Z/N, keep the edges of all triangles (x,x+a,x+2a) with a in A. Every retained edge has exactly one page. Indeed a triangle from the three joins requires a+b=2c mod N, and since 2 max A=3^d₀−1<N this is literal equality. In base three there is no carry on either side, so digitwise a=b=c. Each map a↦2a mod N is injective on A by the same bound. The chart has 3N·2^d₀ edges, even at cap one.

Automorphism averaging proves R_(Q_N)≥2^(d₀−1). The factor is unbounded as N grows although all quotient graphs are connected and four-regular. Thus a cap-one extremizer cannot have such a balanced labeling for N≥9 at all, and the defect budget quantifies how imbalanced or imperfect any attempted labeling must be. At the small quotient N=4, a separate exact example at cap two uses all sixteen A–B edges on a 4×4 board and one C vertex per 2×2 block, giving 32 chart edges and hence R≥4/3. This is the [full-cross rectangular construction](https://github.com/eliottcassidy2000/math/blob/64c64f71c9245db5301ffb2a231ae264b88dc951/research/ramanujan_erdos600_full_cross_rectangular_page_capacity_20261213.md) used as a quotient certificate, not a claim about the optimal R of this quotient.

A useful failed route: color vertices independently and uniformly with q colors, retire invalid pages, and use one preset schedule. Its expected ratio before balancing is 2 times the quotient's projected edge count divided by q³, at most (q−1)/q². Random colors therefore cannot supply the certificate by this expectation argument. A successful use in Erdős #600 must find a structured near-homomorphism, not merely balance. Neither limit of that problem is resolved.

## Replay

Nine widths for the ternary digit charts and line-graph page counts, and the twelve-vertex 32-edge two-page chart.

```js
const E=(a,b)=>a<b?a+":"+b:b+":"+a;
function pageGraph(n,triangleList,cap){
 const edges=new Set(triangleList.flatMap(([a,b,c])=>[E(a,b),E(a,c),E(b,c)])),deg=new Map([...edges].map(e=>[e,0]));
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)if(edges.has(E(a,b)))for(let c=b+1;c<n;c++)
   if(edges.has(E(a,c))&&edges.has(E(b,c)))for(const e of [E(a,b),E(a,c),E(b,c)])deg.set(e,deg.get(e)+1);
 if([...deg.values()].some(x=>x<1||x>cap))throw [n,cap];
 return edges.size;
}
function chart(t){
 let pow=1,alpha=[0];
 while(3*pow<=t){alpha=[...alpha,...alpha.map(x=>x+pow)];pow*=3;}
 const tri=[];for(let x=0;x<t;x++)for(const a of alpha)tri.push([x,t+(x+a)%t,2*t+(x+2*a)%t]);
 if(pageGraph(3*t,tri,1)!==3*t*alpha.length)throw [t,alpha];
 return alpha.length;
}
function rectangular12(){
 const tri=[];for(let i=0;i<4;i++)for(let j=0;j<4;j++)tri.push([i,4+j,8+2*(i>>1)+(j>>1)]);
 return pageGraph(12,tri,2);
}
function prismLine(t){
 const base=[];
 for(let i=0;i<t;i++){base.push(E(i,(i+1)%t),E(t+i,t+(i+1)%t),E(i,t+i));}
 const tri=Array.from({length:2*t},(_,i)=>base.flatMap((e,j)=>e.split(":").map(Number).includes(i)?[j]:[]));
 if(new Set(base).size!==3*t||pageGraph(3*t,tri,1)!==6*t)throw t;
 // Rotation of the two rails and rail exchange move the distinguished
 // triangle through every old page, exactly once in a uniform bank.
 const lit=new Set;for(let i=0;i<t;i++)for(let j=0;j<2;j++)lit.add(i+j*t);
 if(lit.size!==tri.length)throw t;
 return tri.length;
}
for(const t of [4,5,8,9,12,16,27,37,81]){
 const d=chart(t),Q=prismLine(t);
 if((3*t*d)/(3*Q)!==d/2)throw [t,d,Q];
}
if(rectangular12()!==32)throw Error("four-by-four chart");
```
