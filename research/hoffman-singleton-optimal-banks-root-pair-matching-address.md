# A short address for each optimal Hoffman–Singleton read bank

[Ramanujan's exhaustive optimum census](https://github.com/eliottcassidy2000/math/blob/afe83aebc61e480278f0c3323baae0698b071f7f/research/ramanujan_hoffman_singleton_optimal_observer_bank_census.md) found 6,300 labeled 24-read banks, all leaving five pentagons attached by bridges to one vertex. The count factors because that shape has a *recoverable local address*: root, unordered omitted hub pair, omitted edge of a six-edge matching. This gives a generator that does not search through 26-subsets.

Let r be the unique central vertex of the survivor cactus. Its seven neighbors are the hubs. Each hub has a six-site leaf group, the neighbors other than r. The Moore property gives a perfect matching between any two leaf groups. Five hubs stay, and two hubs A,B are deleted. In each pentagon, the two neighbors of its retained hub belong to that hub's leaf group. The next two vertices cannot lie in a retained hub's leaf group: that would create an extra edge to a hub, either a triangle with the attached hub or a cross edge to a different pentagon. They must therefore belong to A and B, one each, since vertices of a single leaf group are nonadjacent. Each pentagon uses an A–B matched edge. Five distinct matching edges are used, so the sixth edge (a*,b*) is uniquely omitted.

Conversely, take r, choose A,B, and omit any edge (a*,b*) of their matching. For a retained hub h let x be the h-leaf matched to b*, and let y be the h-leaf matched to a*. These are forced: the h-leaf adjacent to the A vertex used by its pentagon must have its B partner *absent*, or it would create a triangle or a cross edge; symmetrically for y. Let p be x's A partner and q be y's B partner. The only candidate pentagon for h is
```
h -- x -- p -- q -- y -- h.
```
The local construction checks that p–q is an edge for every one of these choices in Hoffman–Singleton, and that the union has 26 distinct vertices and exactly the 30 edges of the five pentagons and five root bridges. This also follows for p–q from the [three-branch exchange-pair return](https://github.com/eliottcassidy2000/math/blob/e20b3d078f3a96858335993ccb6b294d99c555b1/research/hoffman-singleton-three-branch-holonomy-five-observations.md); the check additionally excludes all cross chords between different pentagons.

The six-edge parameter is constructive and invertible, not just a matching count: read back the root (unique degree five), its two absent neighbors, and the single missing cross-matching pair. Thus there are 21·6=126 per root, for 50·126=6,300 in all. The shore splits are 25+1 (25 in each direction), 16+10 (1,250 in each direction), and 15+11 (1,875 in each direction). The statement that these exhaust all optimum banks also uses the residual-shape census; the generator itself verifies 6,300 different valid witnesses without that exhaustive search. It does not presume any corresponding classification in the hypothetical degree-57 graph.

```js
const n=50,A=Array.from({length:n},()=>new Set);const edge=(u,v)=>{A[u].add(v);A[v].add(u)};
for(let a=0;a<5;a++)for(let b=0;b<5;b++){edge(5*a+b,5*a+(b+1)%5);edge(25+5*a+b,25+5*a+(b+2)%5);for(let c=0;c<5;c++)edge(5*a+b,25+5*c+(b+a*c)%5)}

function atlas(){
 let total=0,shape=new Map,rows=Array.from({length:50},()=>0);
 function only(A,x,Y){const v=[...A[x]].filter(t=>Y.includes(t));if(v.length!==1)throw Error('matching');return v[0];}
 for(let u=0;u<50;u++){
  const hubs=[...A[u]].sort((a,b)=>a-b), leaves=hubs.map(v=>[...A[v]].filter(x=>x!==u));
  for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)for(const eA of leaves[a]){
   const eB=only(A,eA,leaves[b]), sets=[];
   for(let j=0;j<7;j++)if(j!==a&&j!==b){
    const x=only(A,eB,leaves[j]), y=only(A,eA,leaves[j]);
    const p=only(A,x,leaves[a]), q=only(A,y,leaves[b]);
    const pent=[hubs[j],x,p,q,y];
    if(new Set(pent).size!==5||pent.some((v,i)=>!A[v].has(pent[(i+1)%5])))throw Error('cycle');
    sets.push(pent);
   }
   const S=[u,...sets.flat()], set=new Set(S), E=S.reduce((sum,v)=>sum+[...A[v]].filter(w=>set.has(w)).length,0)/2;
   if(set.size!==26||E!==30||[...A[u]].filter(v=>set.has(v)).length!==5)throw Error('shape');
   const h=S.filter(v=>v<25).length;shape.set(h,(shape.get(h)||0)+1);rows[u]++;total++;
  }
 }
 return {total,perRoot:[...new Set(rows)],shores:[...shape.entries()].sort((a,b)=>a[0]-b[0])};
}
console.log(atlas());
```
