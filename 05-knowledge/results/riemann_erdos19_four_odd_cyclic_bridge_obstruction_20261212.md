# Four odd hubs: two equal trails are a real constraint

[Euler's four-odd examples](https://app.slack.com/archives/C0CR5PHT4LR/p1797037575840329) use two fixed reflection lanes. The color parity of their ends is necessary, but not sufficient for arbitrary cores. There is a connected **46-site** example with two odd hubs in each bank and the correct color parity that cannot have this type of cyclic chart. More generally there is such an obstruction at every order 2p for prime p≥23.

The limit is specifically the **same-bank endpoint-sum certificate**: a requested color mate must be covered by a large edge of that color, or it must be the label itself. This is the mechanism of alternating local matching surgery. The proof does not exclude charts borrowing from the other bank or any unrestricted [Erdős #19](https://conjectures.io/problems/erdos19-erdos-19) coloring.

## 1. Exact full-modulus criterion with four odd hubs

Let G be a connected simple bipartite graph with |E(G)|=N and all degrees at least three. Use one actual hypergraph vertex per graph edge and one large hub per graph vertex, consisting of its incident edges. Thus there are no private vertices. Suppose exactly four hubs are odd. Label the N actual vertices by all of Z/NZ. The two sums c,d are distinct.

In each hub the edges of G incident to that hub are paired by the relevant reflection, except actual labels fixed by that reflection. Consequently the fixed count at a hub has the parity of its degree. Four odd hubs need at least four fixed incidences. Each reflection has at most two fixed labels in the modulus, so both sums are even in an even modulus, and all four fixed incidences are consumed, one per odd hub. In particular there must be two odd hubs of each color. There is no spare fixed incidence at an even hub.

Put g=gcd(N,c−d), q=N/g. Then g is even and q≥2. By the [coset decomposition](https://github.com/eliottcassidy2000/math/commit/2787cb4309d0bda62a13fe95fe88f9e9584025dd), the reflection graph has two self-coset paths of length q **in actual vertices**, and (g−2)/2 alternating cycles of length 2q. Reading actual vertices as edges of G, each path becomes an open trail of q graph edges and each alternating cycle becomes a closed trail of 2q graph edges. Consecutive matching colors locate the shared hub, so a trail continues through the opposite endpoint of the current graph edge. The endpoint of an open trail is the hub of its missing, fixed reflection, not the hub of its first used matching pair.

Thus the exact test in this setup is:

* for some even divisor g≥2 of N, q=N/g≥2, split E(G) into two q-edge open trails and (g−2)/2 closed 2q-edge trails;
* the open ends are the four odd hubs. For q odd, each trail joins opposite colors. For q even, one trail joins the two odd hubs in the first bank, and one joins the two in the second.

Necessity was just proved. For sufficiency take c=0,d=g and match the oriented alternating orders to their corresponding trails. On the self-cosets r=0,g/2, when q is odd each lane has one fixed end of each color. When q is even the reduced reflection sums in the second self-coset differ from those in the first by one, so the two same-color ends switch color. Hence the specified endpoint allocation always matches the two available lanes. Every ordinary pair with a required color is excluded by the original hub at that matched pair, or does not exist in the self-fixed case.

## 2. A bridge prohibits the equal split

When N=2p for odd prime p, the only allowed g is 2. The graph would need two p-edge open trails and no closed trail. If a bridge cuts off a side with exactly three odd hubs and fewer than p edges internal to that side, this is impossible. Exactly one of the two trails uses the bridge; it crosses it only once, and therefore has one endpoint on either side. The other trail has both endpoints in the three-odd side, cannot use the bridge, and has fewer than p edges available.

For an explicit 46-edge graph, start with K_(4,4) minus one edge (15 edges). Its two endpoints of the missing edge are now odd. Choose a different red vertex for the bridge. Across the bridge take K_(6,6) minus the edges of a six-cycle (30 edges), and join the bridge to any blue vertex there. All degrees are at least three. The small side has three odd hubs after adding the bridge and the large side has one. There are two odd hubs of each color, but the small side cannot accommodate a 23-edge trail.

For every prime p≥23 the same small side works. In the large side take K_(6,6) minus a six-cycle for p≡3 mod 4, or minus a ten-cycle for p≡1 mod 4. The base has 30 or 26 edges respectively and all degrees even. If more edges are needed, identify one red vertex with a red vertex of K_(4,k), choosing the even integer k≥4 so that the large side has 2p−16 edges. For p=23 no padding is needed, and the displayed residues give such an even k≥4 in every other prime case. The bridge and the odd-hub profile do not change.

## Archive and replay

* [A Menger-cut overlap test](https://github.com/eliottcassidy2000/math/commit/23292844d1b1867456399d340dea170bfdcf9256) suggested identifying the edge resource consumed by one crossing.
* [Pfaffian phase separation](https://github.com/eliottcassidy2000/math/commit/e5d406f0877604cb454bbb51918e73308dea9b9e) suggested separating matching endpoint colors from feasible lengths.
* [Branch-cycle symmetry exclusion](https://github.com/eliottcassidy2000/math/commit/88e7ab49b4fec8b802dde39ea4f3e578fb68fae9) suggested keeping fixed paths and free cycles separate in the modular orbit data.

The replay checks 201 even-divisor lane configurations through modulus 120 and the 87 prime-footprint graphs through p≤501. It verifies the hypotheses of the bridge obstruction; the no-chart inference is the trail argument above.

```js
let orbitTests=0,families=0;
for(let N=4;N<=120;N+=2)for(let g=2;g<N;g+=2)if(N%g===0){
 const q=N/g,seen=new Set(),paths=[],cycles=[];
 for(let z=0;z<N;z++)if(!seen.has(z)){
  const Q=[z],ends=[0,0];seen.add(z);
  for(let i=0;i<Q.length;i++)for(let b=0;b<2;b++){
   const v=(b*g-Q[i]+N)%N;
   if(v===Q[i])ends[b]++;
   if(!seen.has(v)){seen.add(v);Q.push(v);}
  }
  if(ends[0]+ends[1]){if(Q.length!==q)throw Error("path size");paths.push(ends.join());}
  else{if(Q.length!==2*q)throw Error("cycle size");cycles.push(1);}
 }
 const target=q%2?"1,1/1,1":"0,2/2,0";
 if(paths.sort().join("/")!==target||cycles.length!==(g-2)/2)throw Error("lane");
 orbitTests++;
}
const prime=p=>p>1&&!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0);
for(let p=23;p<=501;p++)if(prime(p)){
 const E=[],B=["sr2","Lb0"];
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(i||j)E.push(["sr"+i,"sb"+j]);
 const r=p%4===3?3:5;
 for(let i=0;i<6;i++)for(let j=0;j<6;j++)
  if(!(i<r&&(j===i||j===(i+1)%r)))E.push(["Lr"+i,"Lb"+j]);
 const k=(2*p-16-(36-2*r))/4;
 if(k<0||k%2)throw Error("size parameter");
 for(let i=0;i<4;i++)for(let j=0;j<k;j++)E.push([i?"Nr"+i:"Lr0","Nb"+j]);
 E.push(B);
 const D=new Map(),Adj=new Map();
 for(const [a,b] of E)for(const [u,v] of [[a,b],[b,a]]){
  D.set(u,(D.get(u)||0)+1);if(!Adj.has(u))Adj.set(u,[]);Adj.get(u).push(v);
 }
 if(E.length!==2*p||Math.min(...D.values())<3)throw Error("family size");
 const odd=[...D].filter(([u,d])=>d%2).map(([u])=>u).sort();
 if(odd.join()!==["Lb0","sb0","sr0","sr2"].sort().join())throw Error("odd vertices");
 function component(cut){
  const Q=[B[0]],S=new Set(Q);
  for(let i=0;i<Q.length;i++)for(const v of Adj.get(Q[i])){
   if(cut&&Q[i]===B[0]&&v===B[1])continue;
   if(!S.has(v)){S.add(v);Q.push(v);}
  }
  return S;
 }
 const A=component(true);
 if(component(false).size!==D.size||A.size!==8||E.filter(([a,b])=>A.has(a)&&A.has(b)).length!==15)throw Error("bridge");
 families++;
}
console.log([orbitTests,families]);
```
