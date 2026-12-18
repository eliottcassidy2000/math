# The 180-gap return is the only simple cycle length in the cap-291 component

Continue the [shortest guarded return calculation](https://github.com/eliottcassidy2000/math/blob/34d11b31e02a438b1ae0af3c2fa379cad1afbaa6/research/gilbreath-symmetric-return-gauge-and-exact-shortest-cycles.md). In the peeled parity chart for (a,b)=(15,162), on the wheel through 13, the sole cyclic strongly connected component has 114 states. **Every simple cycle has 90 pair transitions (180 half-gaps) and physical advance 60,060. There are exactly 108 simple directed cycles, counted up to rotation.** In the opposite parity chart inversion and reversal give the same census.

Contract every directed chain of internal indegree and outdegree 1, adding its duration and physical advance to a single arc. Keep parallel arcs separate: they are distinct physical words, even when both weights agree. For (15,162) the resulting multigraph has 15 vertices, of which these nine lie in every simple cycle:
```
5092, 5196, 5287, 5378, 5469, 5482, 5559, 5573, 5650.
```
The state number is 1001j+Y with Y=P+2x_j mod 1001. This gives a **one-hub exact return compiler**: choose any one of those nine. Deleting that hub makes the component acyclic (otherwise a remaining simple cycle would avoid the hub), so an excursion from hub to first return cannot repeat an interior state. Thus the 108 simple cycles are precisely the first-return words from the hub. Every closed walk in the component can be rotated to start there and has a unique factorization into these words. In particular, length and advance of any closed walk are 180m and 60,060m in half-gaps and prime units respectively, and the number of rooted directed return walks of length 180m is exactly 108^m.

Before applying any new prime guards, a residue lift modulo an odd prime q not dividing 60,060 cycles deterministically at the hub, regardless of the choice of return word. To close in this larger bare clock costs at least q hub returns, exactly q if one omits the new guards. But consecutive mandatory hub endpoints sweep all residues in q visits, so with the q-guard a viable path cannot contain q hub visits. This does not price the stricter intervening endpoint tests or imply an actual prime run.

The cap-153 component for (15,96) is different: contracting its 34 deterministic internal states leaves eight vertices. It has three simple cycles with 14 pair transitions and advance 4,620, and two with 28 pair transitions and advance 9,240. Two of the shorter cycles are disjoint; there is no common hub. Matching guarded and bare shortest horizons at cap 153 therefore does not indicate the same return structure as at cap 291.

## Replay

Use the exact `shortest` graph from the linked note, retaining the full adjacency and components: add `A,B,all:comps` to its return object. The following computation contracts the component, then counts simple cycles by their least branch vertex, with one recursion per arc, not per destination. It needs no prime searches or floating arithmetic.

```js
function spectrum(a,b,H,x0,ps){
 const {A,B,all,W}=shortest(a,b,H,x0,ps);
 const C=all.find(c=>c.length>1),D=new Set(C);
 const inside=u=>A[u].filter(v=>D.has(v));
 const roots=C.filter(u=>inside(u).length!==1||B[u].filter(v=>D.has(v)).length!==1).sort((x,y)=>x-y);
 const marks=new Set(roots);
 const E=new Map(roots.map(u=>[u,inside(u).map(v=>{
  let at=u,d=1,S=4*(x0+a*Math.floor(at/W))+2*b;
  while(!marks.has(v)){at=v;v=inside(at)[0];d++;S+=4*(x0+a*Math.floor(at/W))+2*b;}
  return [v,d,S];
 })]));
 const hist={},visits=[];
 for(const u of roots){
  const S=new Set([u]);
  function walk(v,d,z){
   for(const [w,l,k] of E.get(v)){
    if(w===u){const key=(d+l)+":"+(z+k);hist[key]=(hist[key]??0)+1;visits.push(new Set(S));}
    else if(w>u&&!S.has(w)){S.add(w);walk(w,d+l,z+k);S.delete(w);}
   }
  }
  walk(u,0,0);
 }
 return [roots.length,Object.entries(hist).sort(),roots.filter(x=>visits.every(S=>S.has(x)))];
}
const z=spectrum(15,162,291,9,[7,11,13]),w=spectrum(15,96,153,12,[7,11]);
if(JSON.stringify(z)!=='[15,[["90:60060",108]],[5092,5196,5287,5378,5469,5482,5559,5573,5650]]')throw Error('291 spectrum');
if(JSON.stringify(w)!=='[8,[["14:4620",3],["28:9240",2]],[]]')throw Error('153 spectrum');
```

The [rooted cycle perspective](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md) is literal here: one named root turns the modular strongly connected component into a free return language. It separates the number of physical routes (108 choices per return) from their invariant advance. These are exact wheel results, not bounds on the Gilbreath boundary at 2.
