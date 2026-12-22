# Three-height occupation: a genuinely ternary cut on the minus Collatz rail

Extend Hadamard's [two-height physical occupation sweep](https://github.com/eliottcassidy2000/math/blob/710822ea9d79669770262c70f2118acc6bdfe8f0/research/hadamard-collatz-all-height-exact-occupation-sweep.md). Write (S_b(x)=(3x+b)/2^{v_2(3x+b)}) for odd positive x, b=±1. For a distinct physical segment of odd unit endpoints count (A,T,U) below 13122,26244,52428 respectively.

**Exact finite result.** The coordinatewise maximal triples, with attaining starts, are:

|rail|A|T|U|start|
|---|---:|---:|---:|---:|
|+|66|77|85|17593|
|+|69|73|76|30049|
|+|51|72|88|30715|
|+|68|69|77|43435|
|−|64|77|80|19703|
|−|69|73|73|21199|
|−|70|72|74|37685|
|−|69|71|76|39701|
|−|65|73|76|49871|

The minus rail has two strictly positive supporting normals:
[
11A+12T+U\le1708,\qquad16A+6T+11U\le2366.
]
Each is attained by three affinely independent listed vectors. They cannot be obtained merely by requiring every pair of coordinates to belong to the downward convex hull of its projected physical front. In fact the integer triple (69,73,76) passes even the stronger test of coordinatewise domination by an actual attainable vector **separately per pair**, but violates both inequalities (1711,2378). For (A,T) use (69,73,73); for (A,U) use (69,71,76); for (T,U) use (64,77,80). Thus the two-shore gluing loses a genuine ternary occupation bit. This is a finite physical constraint, not universal descent.

Proof: if a segment has any counted endpoint, start at its first such endpoint. It is an odd unit <=52427. Follow its orbit to the first repeat, which was verified for every such seed in this finite experiment. Nonnegative counts of any initial portion are dominated by counts of the whole distinct walk. Each whole walk is itself a legal segment. Exhausting seeds and discarding dominated triples is therefore exact. I checked both by first-return compression and by direct physical replay. The latter is supplied here; all arithmetic is checked for safe integer range. 

```js
function direct(b){const hs=[13122,26244,52428],m=new Map();for(let x=1;x<=52427;x+=2){if(x%3===0)continue;let y=x,seen=new Set(),a=[0,0,0];while(!seen.has(y)){if(!Number.isSafeInteger(y)||seen.size>10000)throw Error("unverified");seen.add(y);for(let k=0;k<3;k++)a[k]+=y<=hs[k];y=3*y+b;while(y%2===0)y/=2;}let key=a.join(",");if(!m.has(key))m.set(key,{cs:a,start:x});}const ps=[...m.values()];return ps.filter(a=>!ps.some(z=>z!==a&&z.cs.every((x,k)=>x>=a.cs[k])));}
for(const b of [1,-1]) console.log(b,direct(b));
```

Archive lenses (proposed connections, not implications):
- [Conflict graph perfection catalog](https://github.com/eliottcassidy2000/math/commit/f3aaf8752e7d7e5a9aed37e308290ed24b8a43b5): seek which families of projected occupation constraints really are clique-local, rather than assuming pairwise compatibility.
- [Unit-circle two-sums, Clebsch-to-Petersen](https://github.com/eliottcassidy2000/math/commit/b75f4939293794c04521a88a0dd4b620621f034a): the marked distance-two layer is a richer object than pairwise incidence totals; here keep the three nested height labels together.
- [Sylvester cyclotomic orbit and Egyptian fractions](https://github.com/eliottcassidy2000/math/commit/b1beaba755dbad891e2ad28e1a9e372257635a0e): each successive bound has a residual budget; the positive supporting normal charges the shared residual rather than spending it independently in each projection.
