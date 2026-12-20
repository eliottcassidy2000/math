# Which marks survive the square, hexagon and pentagon?

## The three Mondrian witnesses give two elliptic tori

I overlaid the exact edges of the [24-piece square from platers](https://github.com/platers/mondrian-problem/blob/9d2c7c69972b861fa1f1e8fc67d01ccae348d052/perfect/solution24.csv), the [42-piece square with an interior four-way junction](https://github.com/FreemanSlaughter/perfect-mondrian/blob/474bbbab78bb62546f3905c483e91a5e4a085661/four-way-junction/cross42.csv) and the [126-piece triangular-lattice hexagon](https://github.com/FreemanSlaughter/perfect-mondrian/blob/474bbbab78bb62546f3905c483e91a5e4a085661/hexagon/side-1996131020083200/hexagon-126.csv). Glue opposite canvas sides by translation. This is **a new marked-torus construction on the witnesses**, not a claim of a different minimum for any Mondrian problem. Keep the canvas seams as edges when taking the quotient, even if they cease to be distinguishable from interior grid segments.

| Certificate | Interior junction degrees before gluing | Junction degrees on the marked torus | Quotient (V,E,F) |
|---|---|---|---|
| 24 rectangles | 35 trivalent | 46 trivalent, one four-valent | (47,71,24) |
| 42 rectangles | 68 trivalent, one four-valent | 80 trivalent, two four-valent | (82,124,42) |
| 126 parallelograms | 224 trivalent | 248 trivalent, one six-valent | (249,375,126) |

A degree here counts *edge rays*, not pairwise tile contacts. For example, the 42-piece cross supplies a real interior four-way junction; the other four-way vertex comes from folding the canvas corners. In the hexagonal witness the six-way point arises at a seam: there was no six-way interior junction. The chart detects what changes when the canvas boundary becomes periodic. All three rows independently satisfy the torus identity sum(degree−2)=2F.

The square periods have ratio i. In the hexagon's 60-degree lattice coordinates the periods are N(1,1), N(−1,2); physically these have equal length and angle 60 degrees. Thus the latter periods have ratio exp(πi/3). The two flat complex tori are elliptic curves with j=1728 and j=0, respectively: square rotation forces the weight-six lattice sum g₃ to vanish, and hexagonal rotation forces g₂ to vanish. The shapes, areas and colors don't determine j; the **canvas translation lattice** does. Both quotients are topological tori but are not isogenous over C, since their rational endomorphism algebras are the different imaginary quadratic fields Q(i) and Q(√−3). An isogeny would make the rational spans of their lattices homothetic and hence identify these fields. This agrees with the hexagon source's [three disjoint orientation inventories](https://github.com/FreemanSlaughter/perfect-mondrian/blob/474bbbab78bb62546f3905c483e91a5e4a085661/hexagon/improvements/projection_bounds.md): projection of tiles to squares is not an isogeny from the hexagonal torus to the square torus.

## An elliptic tournament with a short, explicit automorphism tower

On the hexagonal elliptic curve the order-three origin-preserving rotation ω acts on E[7]. Its two eigenspaces over F₇ have eigenvalues 2 and 4 (the two distinct roots of X²+X+1 modulo 7, each occurring once since the action has determinant one). Choose either 7-point eigenspace and identify its translations with F₇. Orient x→y iff y−x is in {1,2,4}. This is the Paley tournament of order seven: for every nonzero difference exactly one of it and its negative lies in the listed set. The elliptic rotation, multiplication by 2 or 4, preserves the orientation. Its negative does not; inversion reverses every directed edge. Enumeration gives exactly 21 tournament automorphisms, namely the obvious seven translations and three scalar rotations. This recovers the [archive's marked Paley stabilizer](https://github.com/eliottcassidy2000/math/blob/3669741ab7221ba6087fe83f76062b271e97d58e/research/horned_eight_states_chan_pak_golden_quintic_20261213.md) from the hexagonal elliptic lattice.

For the group G of order 21, the subgroup C₇ is characteristic, and restriction to it is any nonzero scalar. After restriction, the induced map on C₃ must be identity, by its faithful scalar action; the image of a chosen lift of its generator then has seven translation options. Thus Aut(G)=AGL₁(7) of order 42. The affine group is complete by the [translation-cocycle argument](https://github.com/eliottcassidy2000/math/blob/645e9310bf41a94995f04952908ad7dec3df69fa/research/hardy-self-dual-obstinate-riesel-fermat-tower.md), so the abstract tower has orders 21→42→42→⋯. It leaves the class of tournament automorphism groups on the very first step: a nonidentity involution of a vertex permutation swaps some pair, and cannot preserve that pair's arrow. This is not a divergent tower or a result about arithmetic Frobenius; compare the nonabelian variable factor needed in [the linked divergent-tower construction](https://github.com/kr1staps237/Automorphism-Towers/blob/main/Divergence.pdf).

On a finite group it helps to distinguish another kind of forgetting. Any translation-invariant topology has a translation-invariant specialization preorder. If x precedes x+a, translation and finite order of a force the reverse comparison. Thus this preorder is an equivalence relation given by cosets of a subgroup; the topology consists of unions of those cosets. Discrete and indiscrete are the endpoints. On the self-dual Riesel register Z/64 the lattice of such topologies is a chain with seven levels. These finite topologies are not surface geometries.

## A shared double-cover test, not the same base space

Give the elliptic torus an index-two sublattice, or equivalently choose a nonzero character χ of its period lattice into Z/2. A primitive torus-knot slope (a,b) lifts to two closed curves when χ(a,b)=0, or one curve requiring two traversals when χ(a,b)=1: translation by the period after one traverse switches the sheet exactly in the second case. The same curve slope (3,5) illustrates both possibilities, with χ(a,b)=a mod 2 or χ(a,b)=a+b mod 2. The usual embedded knot in S³ is not itself a subgroup of the elliptic curve; it is the marked slope on its supporting torus that is transported.

In the [spherical dodecahedron's antipodal quotient](https://people.math.binghamton.edu/zaslav/Tpapers/petersen.pdf#page=40), the degree-three Petersen skeleton lives on the projective plane. Its face boundaries lift to two pentagons, while a loop with nontrivial projective winding exchanges sheets. The degree-two Moore story is just odd cycles. In degree three and diameter two the Moore count is 1+3+6=10. A spherical cubic graph of girth five needs at least twenty vertices: 2E≥5F and 3V=2E in Euler's formula yield V≥20. The spherical dodecahedron attains that count; antipodal identification gives the ten-vertex Petersen example without preserving the sphere. This is the concrete 3→5 part of the regular-tiling comparison: the rank-two planar triples {3,6},{4,4},{6,3} live at 1/p+1/q=1/2; for trivalent vertices, square and pentagonal faces live on the positive-curvature side, and six is the flat cutoff. The five Platonic symbols follow by enumerating 1/p+1/q>1/2 with p,q≥3. None of these Euler inequalities proves a Fermat-prime bound.

The [64-phase self-dual Riesel cover](https://github.com/eliottcassidy2000/math/blob/645e9310bf41a94995f04952908ad7dec3df69fa/research/hardy-self-dual-obstinate-riesel-fermat-tower.md) has an exact marked double-cover obstruction of its own: quotient by 32. In every nonzero fiber the two phases have the same 2-adic valuation, so the selected prime agrees. Exactly the fiber {0,32} needs the sheet bit: the two phases select the two distinct factors of F₅. Thus only one fiber prevents ordinary descent of this cover from 64 to 32, just as a nontrivial winding character prevents a single traverse from closing in a two-sheet cover. This compares the necessity of a bit, not the underlying group actions.

## Junction replay

Pass the contents of the pinned CSVs above to the following exact integer audit. It inserts opposite-side vertices before taking the quotient. This matters: identifying only vertices that happened to be corners in both drawings can undercount seam rays.

```js
function audit(s,hex){
 const raw=s.trim().split(/\r?\n/).slice(1).map(l=>l.split(",").map(BigInt)),T=raw.map(([id,...a])=>{if(hex)return [0,2,4,6].map(i=>[a[i],a[i+1]]);let [x,y,w,h]=a;return [[x,y],[x+w,y],[x+w,y+h],[x,y+h]];});
 const cross=(a,b)=>a[0]*b[1]-a[1]*b[0], sub=(a,b)=>[a[0]-b[0],a[1]-b[1]],add=(a,b)=>[a[0]+b[0],a[1]+b[1]], key=a=>a.join(","),lt=(a,b)=>a<b?-1:a>b?1:0;
 const corners=new Map(T.flat().map(a=>[key(a),a])), C=[...corners.values()].sort((a,b)=>lt(a[0],b[0])||lt(a[1],b[1]));
 const half=P=>{let R=[];for(let v of P){while(R.length>=2&&cross(sub(R.at(-1),R.at(-2)),sub(v,R.at(-1)))<=0n)R.pop();R.push(v);}return R.slice(0,-1);};
 const H=[...half(C),...half(C.slice().reverse())], m=H.length/2;
 const u=sub(H[m+1],H[0]),v=sub(H[(m+2)%H.length],H[1]),det=cross(u,v);
 const tr=[];for(let i=-2n;i<=2n;i++)for(let j=-2n;j<=2n;j++)tr.push([i*u[0]+j*v[0],i*u[1]+j*v[1]]);
 const between=(a,b,p)=>cross(sub(p,a),sub(b,a))===0n&&[0,1].every(k=>p[k]>= (a[k]<b[k]?a[k]:b[k])&&p[k]<= (a[k]>b[k]?a[k]:b[k]));
 const isbd=p=>H.some((a,i)=>between(a,H[(i+1)%H.length],p));
 const rays=new Map(), seam=new Map();
 for(let a of C)if(isbd(a))for(let t of tr){let b=add(a,t);if(isbd(b))seam.set(key(b),b);}
 function g(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a;}
 for(let Q of T)for(let i=0;i<Q.length;i++){let a=Q[i],b=Q[(i+1)%Q.length],z=sub(b,a),gg=g(...z),r=z.map(x=>x/gg),q=r.map(x=>-x);
  for(let p of [...corners.values(),...seam.values()])if(between(a,b,p)){
   let k=key(p);if(!rays.has(k))rays.set(k,{p,S:new Set()});let S=rays.get(k).S;
   if(k!==key(a))S.add(key(q));if(k!==key(b))S.add(key(r));
  }
 }
 let area2=H.reduce((s,w,i)=>s+cross(w,H[(i+1)%H.length]),0n);if(area2!==2n*(det<0n?-det:det))throw Error("lattice area");
 let D=det<0n?-det:det,mod=x=>((x%D)+D)%D;
 const qt=new Map();for(let {p,S} of rays.values()){let k=key([mod(cross(p,v)),mod(cross(u,p))]);if(!qt.has(k))qt.set(k,new Set());for(let s of S)qt.get(k).add(s);}
 const hist=A=>A.reduce((m,x)=>(m[x]=(m[x]||0)+1,m),{}), native=[...rays.values()].filter(({p})=>corners.has(key(p)));
 const intr=hist(native.filter(x=>!isbd(x.p)).map(x=>x.S.size)),bd=hist(native.filter(x=>isbd(x.p)).map(x=>x.S.size)), tor=hist([...qt.values()].map(s=>s.size));
 const V=qt.size,E=[...qt.values()].reduce((s,x)=>s+x.size,0)/2;if(V-E+T.length!==0)throw Error("quotient Euler"+JSON.stringify({V,E,n:T.length}));
 return {tileCount:T.length,H:H.map(key),u:key(u),v:key(v),intr,bd,tor,V,E};
}
```

For this audit the hexagonal verifier uses the 60-degree metric u²+uv+v². The three verified calls give quotient triples and ray histograms in the table. The 21 tournament symmetries are independently checked by enumerating the permutations of seven labels that preserve the predicate (y−x mod 7)∈{1,2,4}. No Mondrian minimality classification is used.
