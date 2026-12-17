# Facial directed-cycle parity reads the projective sheet bit

Equip the edges of a closed triangulated surface with tournament orientations: restrict a tournament on all vertices to the mesh edges. This observes **orientations modulo vertex switching**, not circulations, and ignores all unused tournament chords. Keep the actual marked triangular faces. Let x be the F₂ edge vector of reversals from a fixed vertex order, let δx be its named face XOR syndromes, and let Q(x) be the parity of the number of marked faces directed cyclically.

Then for any x,y with δx=δy, write d=x+y. The difference is the cup-square pairing:
```
Q(y)+Q(x) = < [d] ∪ [d], [surface] >.
```
In particular on the projective plane this is exactly the relative sheet bit. Every linear facial XOR is blind to it. On a closed orientable surface the difference is zero. For the mod-2 projective cup product see [Hatcher, §3.2](https://pi.math.cornell.edu/~hatcher/AT/ATch3.pdf).

## Proof and the sharp observer

On a face a<b<c use coordinates (u,v,w)=(x_ab,x_bc,x_ac). Its directed-cycle indicator over F₂ is w+uv+uw+vw. This follows by testing the two directed cyclic orientations (u,v,w)=(0,0,1),(1,1,0). The polar term obtained by adding d to x is, because δd=0, just the sum of the three coordinatewise products x_e d_e on that face. Each edge is incident to two faces, so summing cancels the polar term. It remains to evaluate Q(d). Writing w=u+v on each face, the same polynomial becomes uv=d_ab d_bc, exactly the ordered simplicial cup square. A switching difference is a coboundary, hence has zero square; thus Q is switching invariant even on a nonzero face syndrome.

In a connected triangulation of RP², there are exactly F−1 independent facial XORs (the only face relation is the sum of all faces). The nonzero class in H¹(RP²;F₂) has nonzero square. Thus those F−1 linear readings and Q determine a switching class, and F bits are optimal since E−V+1=F. A general nonfacial linear loop could also supply the missing bit; the point is that an aggregate of *facial triangle* tests does it without choosing that loop. For an absolute choice of sheet bit at a nonflat syndrome, calibrate Q against any reference orientation with that same syndrome.

One can also characterize every switching-invariant mask of facial cyclicity readings. Give each face a coefficient m_f in F₂ and sum the cyclic indicators with those weights. For a switching difference d, the coefficient of x_e in its change is d_e times the sum of the two incident face weights. A cut can be chosen with d_e=1 at any marked edge. Hence invariance for every orientation requires the face mask to be a 2-cycle. Conversely for a 2-cycle the polar term cancels and evaluation of the square of a coboundary vanishes. On a connected closed surface only the empty mask and the full face mask are invariant. Thus on a higher-genus surface changing which facial triangle bits are aggregated cannot manufacture several extra switching-invariant bits by this mechanism.

## What subdivision preserves

Let I be the subdivision chain map. On **difference cochains** the readback I* XORs along old edges, and its facial syndrome is the XOR over each parent face's descendants. The [marked geodesic chain retract](https://github.com/eliottcassidy2000/math/blob/767a6d5af00bf7f60bd2a4ad56bda06191dc23b5/research/littlewood-golden-geodesic-recursive-marked-refinement-split.md) gives a lift r* with I*r*=1 under its stated symmetry assumptions. By naturality of the square on H¹, Q_fine(x)+Q_coarse(I*x) depends only on the named fine syndrome: taking a different x with the same syndrome changes the two terms equally. It vanishes on flat states, since x itself then evaluates by the cup square, and can be evaluated on any reference orientation for a nonflat syndrome. This is about the bit on difference cochains and does not turn an arbitrary orientation into a valid primal circulation.

## The six-vertex test and the historical archive

Use exactly the [previous marked torsion bank](https://github.com/eliottcassidy2000/math/blob/9743a3b94d9f3987bad0b41211af86a87fe0127f/research/gauss-absolute-shtuka-marked-tournament-hypergraph-torsion-test.md): faces {i,i+1,5} and {i,i+1,i+3}, i modulo five. The vertex links are 5-cycles; this connected closed triangulation has Euler characteristic one, hence is RP². Flip 02,03,13,14,24. Every face XOR stays fixed and the Q bit changes on every starting orientation. The nonfacial 012 loop detects the change. From the all-forward order only facial triple 024 becomes cyclic. The 32,768 orientations give 512 syndromes and 1,024 switching classes; each class contains 32 orientations.

This links distinct uses from the [March connected hypergraph enumeration](https://github.com/eliottcassidy2000/math/commit/b7d648bc10d6), [April cycle covers and purity](https://github.com/eliottcassidy2000/math/commit/ca38e476380f), [May named owner triples](https://github.com/eliottcassidy2000/math/commit/0bef8c6c6ebe), [July binary even covers](https://github.com/eliottcassidy2000/math/commit/f9870965f45c), [October modular-tree fibers](https://github.com/eliottcassidy2000/math/commit/62430ddb33e6), and [November marked cycle returns](https://github.com/eliottcassidy2000/math/commit/0360192113ba). The [longer historical map](https://github.com/eliottcassidy2000/math/blob/824d55c54653181dd47fa75d49f595e7db709533/research/littlewood-tournament-fractal-cycle-memory-hypergraph-lineage.md) distinguishes the entire cyclic-triple hypergraph, transitive-face complexes, and cycle-conflict data. Here the *faces are fixed externally* and cyclicity is a scalar measured on them. Neither this sheet observer nor those other hypergraph carriers identify the missing absolute-shtuka definition.

## Replay

```js
const E=[],ix=new Map();for(let a=0;a<6;a++)for(let b=a+1;b<6;b++){ix.set(a+','+b,E.length);E.push([a,b]);}
const edge=(a,b)=>ix.get(Math.min(a,b)+','+Math.max(a,b));
const F=[];for(let i=0;i<5;i++)for(const q of [[i,(i+1)%5,5],[i,(i+1)%5,(i+3)%5]])F.push(q.sort((a,b)=>a-b));
const faces=F.map(([a,b,c])=>[edge(a,b),edge(b,c),edge(a,c)]);
function reads(x){let s=0,Q=0;faces.forEach(([i,j,k],f)=>{
 let u=x>>i&1,v=x>>j&1,w=x>>k&1;s|=(u^v^w)<<f;Q^=w^(u&v)^(u&w)^(v&w);
});return [s,Q];}
const cuts=[];for(let y=0;y<32;y++)cuts.push(E.reduce((z,[a,b],i)=>z|(((y>>a^y>>b)&1)<<i),0));
const flip=[[0,2],[0,3],[1,3],[1,4],[2,4]].reduce((z,[a,b])=>z^(1<<edge(a,b)),0);
const M=new Map(), sy=new Set();
for(let x=0;x<1<<15;x++){
 const [s,Q]=reads(x),[ds,dQ]=reads(x^flip);if(s!==ds||Q===dQ)throw Error('flip');
 const key=2*s+Q,a=Math.min(...cuts.map(y=>x^y));sy.add(s);
 if(M.has(key)&&M.get(key)!==a)throw Error('shadow collision');M.set(key,a);
}
if(sy.size!==512||M.size!==1024||new Set(M.values()).size!==1024)throw Error('count');
if((((flip>>edge(0,1))^(flip>>edge(1,2))^(flip>>edge(0,2)))&1)!==1) throw Error('loop');
console.log({orientations:1<<15,syndromes:sy.size,switchingClasses:M.size});
```
