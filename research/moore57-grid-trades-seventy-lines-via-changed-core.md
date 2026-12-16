# The changed cells themselves force at least 70 changed lines

This adds the girth constraint on the **changed-cell induced subgraph** to the [static-rectangle witness inequality](https://github.com/eliottcassidy2000/math/blob/45bae9aa8b73c12f36a19f2a11ed07ddae077ab3/research/ramanujan_moore57_grid_trade_static_rectangle_bound.md) and the [known 30-line individual lower bound](https://github.com/eliottcassidy2000/math/blob/71a685cbeaf13afac3735a4b643bb2c26000e490/research/moore57-grid-trades-at-least-thirty-lines.md). Two different completions of one labeled degree-57 grid must change at least **70** rows plus columns. If precisely 30 rows change, all 56 columns must change. The only possible equality profile at 70 is (35,35), and it forces a 30-regular girth-at-least-five subgraph on 901 through 907 changed cells.

Let R<=C be the two affected-line counts, x=56-R, y=56-C. Let q be the smallest number of replaced neighbors that survives the previous pointwise certificate
`max(x,y)+2 <= s < min(R,C),`
`s*max(0,x+y+2-s)+max(0,x+y+s-55,x+y+3-R)<=xy.`
If none survives, there is no trade. Define l=max(0,x+y+q-55,x+y+3-R), the guaranteed direct-neighbor count in the common static rectangle, from the same certificate.

Let W be all changed cells. Every lost neighbor of a changed cell is also changed (a lost edge changes both endpoints). Thus H[W] has minimum degree at least q. Its balls of radius two have at least 1+q² sites because there are no triangles or squares. On the other hand each changed cell has at least l direct neighbors in the static rectangle, and each of the xy static cells sees at most R changed cells because it sees at most one per affected row. Therefore
`l*(1+q²) <= l*|W| <= R*x*y.`
Together the inequalities yield the first possible C at R=30,31,32,33,34,35 as 56,45,42,39,38,35. For R>=36 the sum is at least 72 directly. The (35,35) case has q=30 and l=17, hence |W|<=floor(35*21²/17)=907. If even one vertex of H[W] has degree 31 or greater, its radius-two ball already has >=1+31*30=931 vertices, contradiction. Hence it must be regular of degree 30 in both completions. No existence of this near-Moore subgraph is asserted.

Replay of the entire small integer screen:
```js
function ok(R,C) {
  const x=56-R,y=56-C;
  for(let q=Math.max(x,y)+2;q<R;q++) {
    const l=Math.max(0,x+y+q-55,x+y+3-R);
    if(q*Math.max(0,x+y+2-q)+l>x*y)continue;
    return l*(1+q*q)<=R*x*y;
  }
  return false;
}
if([30,31,32,33,34,35].map(R=>{
 for(let C=R;C<=56;C++)if(ok(R,C))return C;
}).join()!= '56,45,42,39,38,35')throw Error('wrong boundary');
```

This is a restriction on differences of two completions, so it does not require or imply existence of even one Moore graph.
