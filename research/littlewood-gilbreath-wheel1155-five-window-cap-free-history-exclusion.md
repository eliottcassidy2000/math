# Inverting the four-gap register rules out both five-window repairs

**Finite-exact, with no carrier-gap cap.** Start with the [six compulsory windows](https://github.com/eliottcassidy2000/math/blob/4543ade907b3d041afcde0851f40983858ec05e2/research/littlewood-gilbreath-wheel1155-six-window-minimal-mod19-obstruction.md) of the old wheel-1155 fourth-row frame from x≡527, with closing physical offset 1250. Hardy’s [local contraction](https://github.com/eliottcassidy2000/math/blob/fc372b6ce2da9b16744214b8c2c8481976c2ca5d/research/hardy-gilbreath-six-window-joint-prime-envelope.md) permits a local branch at every prime if one drops either 112–151 or 235–256, but did not require incoming histories and carriers. In both repairs require every other named physical window to use some literal tile from the old marked catalog, with at least one retained branch. Allow arbitrary positive bridge gaps and all old marked endpoints, not only the marks from one optimum.

**No such packing crosses the frame on the wheel with 13, 17, 19 and 23 adjoined.** This is stronger than the capped marked-path test: it follows from a necessary condition at the incoming four-gap histories, without searching the bridges. Even one surviving branch per named tile is impossible. New internal words or relocated windows are outside the claim.

| Dropped interval | Phases through 23 with legal local branches and endpoints | Phases also admitting positive, wheel-legal incoming histories at all five tiles |
|---|---:|---:|
| 112–151 | 3 | 0 |
| 235–256 | 12 | 0 |

Dropping 112–151 leaves three phases, and in all three both 235–256 and 492–520 have no incoming history. Dropping 235–256 leaves twelve phases. Nine have no incoming history at 340–361. The remaining three, with common first three residues `(12,10,9)` at `(13,17,19)`, all fail at 277–295. The six-window obstruction is therefore not repaired by deleting a single named tile in this old catalog, despite the local admissible envelopes.

## Inverting the triangular state

If the right edge is E=(e0,…,ed), the preceding right edge E' must satisfy e(i+1)=abs(e(i)−e'(i)). Thus independently choose each e'(i) from {e(i)−e(i+1), e(i)+e(i+1)} and discard negative values. Recursively repeat on the shorter edge, appending the current raw gap e0 at the end of each returned history. **Require e0>0 at every recursive call.** Allowing a zero in the history creates false repairs. This enumerates every possible positive history, including arbitrary magnitudes, and checks its actual cumulative positions in the shared phase. Each enumerated candidate's forward differences reconstruct the original mark by the same identities.

For a fixed phase, each tile can retain its own internally legal branch and incoming history. We do not require that those histories concatenate; this is a deliberately weaker necessary condition. Its failure proves the result for every permissible carrier, not just for connector gaps up to a test cap.

## Exact replay

Use the [wheel primitive census](https://github.com/eliottcassidy2000/math/blob/0eec8b59bb2e5df627209244b2d7135d30fec5e0/research/euler-gilbreath-wheel1155-primitive-span18-pricing.md) through P, changing `u+y<=18` to `u+y<=39`. Then append this self-check. History counts are over compatible tile-mark/history pairs; duplicate histories at different marks do not matter for the existence test.

```js
const check=(()=>{
const end={"112":151,"235":256,"277":295,"340":361,"382":400,"492":520};
const ps=[13,17,19,23];

function histories(E){
 if(E[0]<=0)return [];
 if(E.length===1)return E[0]>0?[[E[0]]]:[];
 let Z=[[]];for(let i=0;i<E.length-1;i++){let a=new Set([E[i]+E[i+1],E[i]-E[i+1]]);Z=Z.flatMap(z=>[...a].filter(y=>y>=0).map(y=>[...z,y]));}
 return Z.flatMap(z=>histories(z).map(w=>[...w,E[0]]));
}
return [112,235].map(omit=>{
 const req=Object.keys(end).map(Number).filter(x=>x!==omit),R=[];
 function go(rs){
  const good=s=>s>=0&&rs.every((r,j)=>(r+2*s)%ps[j])&&[3,5,7,11].every(p=>(527+2*s)%p);
  if(!good(0)||!good(625)||req.some(x=>!P.some(g=>g.from===x&&g.to===end[x]&&g.paths.some(w=>{let k=x;return good(k)&&[...w].every(c=>good(k+=+c));}))))return;
  if(rs.length<ps.length){for(let r=1;r<ps[rs.length];r++)go([...rs,r]);return;}
  let H=req.map(x=>P.filter(g=>g.from===x&&g.to===end[x]).filter(g=>g.paths.some(w=>{let k=x;return [...w].every(c=>good(k+=+c));})).flatMap(g=>histories(g.start.slice(1))).filter(w=>{let k=x;return [...w].reverse().every(c=>good(k-=c));}));
  R.push([rs,H.map(v=>v.length)]);
 }
 go([]);return [omit,R];
});
})();
const want=[[112,[[[12,3,14,1],[0,2,0,5,0]],[[12,3,14,9],[0,1,3,3,0]],[[12,3,14,12],[0,2,3,5,0]]]],[235,[[[2,6,9,7],[2,5,0,9,3]],[[2,6,9,12],[4,5,0,9,0]],[[2,10,9,2],[6,0,0,1,1]],[[2,10,9,7],[6,0,0,11,1]],[[2,10,9,12],[6,0,0,11,0]],[[2,11,9,7],[4,5,0,9,3]],[[2,11,9,12],[4,5,0,9,0]],[[12,6,9,7],[4,0,0,9,6]],[[12,6,9,12],[8,0,0,17,0]],[[12,10,9,2],[10,0,4,4,2]],[[12,10,9,7],[10,0,2,11,2]],[[12,10,9,12],[10,0,4,22,0]]]]];
if(JSON.stringify(check)!==JSON.stringify(want))throw Error("history census");
```

This is a wheel exclusion for a specified old-catalog repair, not a theorem about arbitrary fourth-row words or an asymptotic result for primes.
