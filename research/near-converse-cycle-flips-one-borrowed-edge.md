# The first shell below converse in the cycle-flip graph

Let T be a regular tournament on n=2m+1≥5 vertices. An edge of the flip graph reverses any simple directed cycle of length at least three. Let S be obtained from the converse of T by flipping back one directed triangle Q. Write E=T minus the three arcs of Q. Let D count unordered partitions of E into m simple directed cycles of length at least three. For each of the three physical edges e of Q, let D_e count unordered partitions of E plus the two opposite directed arcs on e into m simple directed cycles of length at least three.

S has distance at least m from T, since nm−3>n(m−1). The exact number of length-m geodesics to S is

    m! D + (m!/2) Σ_e D_e.

Zero means only that distance is greater than m. Length-two cycles are excluded from the partitions.

## Proof

More generally, for two regular boards, let k_v be half the number of edges at v that agree at the endpoints of the walk. For an m-flip walk, let o_v count cycles omitting v, and let r_v count extra pairs of uses of physical edges incident with v, beyond their required odd/even parities. The actual flip incidence at v is both 2(m−o_v) and 2(m−k_v)+2r_v. Hence o_v+r_v=k_v. In particular, repeated edges have both ends in the agreement support; a vertex outside it forces at least m flips for any walk.

For a triangle agreement graph k_v=1 exactly on Q, so there is at most one borrowed edge, necessarily in Q. If none is borrowed, the m cycles use exactly E as originally directed and can go in any order. If one is borrowed, it is used twice, in opposite directions. Its two copies must be in distinct simple cycles of length at least three. Of the m! orders of these cycles exactly half put the copy oriented as in T first. These and only these orders are legal: every other physical edge is used exactly once, in its original orientation. Ordered cycle lists and graph geodesics determine each other. The borrowed case has m−1 Hamilton cycles and one cycle of length n−1, missing the third triangle vertex; the plain case has three omissions counted with multiplicity on Q.

The result is a marked refinement, not an all-order intrinsic characterization of converse or a bound on the flip-graph diameter.

## Seven-site replay

Pairs (plain paths, borrowed-edge paths), with their number of triangles beside them:

- Mask 2079175: (36,6) ×7; (18,27) ×7.
- Mask 1567175: (12,12) ×3; (42,36) ×2; (54,24) ×6; (18,27) ×3.
- Mask 1530695: (42,36) ×14.

In particular, all 42 marked cases have a nonzero borrowed-edge contribution. In the second root class three triangles give exactly as many borrowed paths as plain paths. These cases do not falsify seven-site converse recognition: totals are strictly greater than the converse path counts 6, 18, 48, respectively.

```javascript
const n=7, E=[], ei=Array.from({length:n},()=>Array(n));
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  ei[i][j]=ei[j][i]=1<<E.length; E.push([i,j]);
}
const mc=new Map();
function rec(p,s,m){
  const t=p.at(-1),a=p[0];
  if(p.length>2)mc.set(m|ei[t][a],p.length);
  for(let j=a+1;j<n;j++)if(!(s>>j&1))rec([...p,j],s|1<<j,m|ei[t][j]);
}
for(let i=0;i<n;i++)rec([i],1<<i,0);
const fs=[...mc].map(([m,l])=>[m,l,E.map(([i,j],k)=>[i,j,k]).filter(([i,j,k])=>m>>k&1)]);
const nb=a=>fs.filter(([m,l,e])=>{
  let s=0; for(let [i,j,k] of e)s+=1<<(3*((a>>k&1)?i:j));
  return s===e.reduce((t,[i,j,k])=>t+(1<<(3*((a>>k&1)?j:i))),0);
}).map(([m,l])=>[a^m,l]);
const all=(1<<21)-1;
for(let a of [2079175,1567175,1530695]){
  const L=nb(a),hist={};
  for(let [b,l] of L)if(l===3){
    const R=nb(b^all); let c=0,d=0;
    for(let [x,lx] of L)for(let [y,ly] of R){
      const z=mc.get(x^y);
      if(z){if(z+lx+ly===18)c++;else if(z+lx+ly===20)d++;else throw Error([z,lx,ly]);}
    }
    hist[[c,d]]=(hist[[c,d]]??0)+1;
  }
  console.log(a,hist);
}
```
For the middle edge, an undirected cycle support suffices: two regular boards differing exactly on that support orient it as a directed cycle by balance.
