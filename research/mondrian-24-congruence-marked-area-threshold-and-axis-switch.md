# Marking the two side congruences raises the 24-tile stability barrier

Keep the published 16128×13200 outside rectangle, the two labeled contact graphs, and the original tile areas 8,870,400. On the same contact graphs, require every tile width to keep its original residue modulo a and every **full height** its original residue modulo b. Let E(a,b) be the least possible maximum tile-area error of a distinct positive integer layout.

The [unmarked threshold](https://github.com/eliottcassidy2000/math/blob/63b52e47a9c2465335bb4e3f8dbdaad1e04e7e56/research/mondrian-24-sharp-integer-area-perturbation-threshold.md) is 3,465. With congruence marks, the exact two-axis frontier is

    E(a,b) = min(3960a,3465b)

whenever the selected width branch has a≤1511 or the selected height branch has b≤959 (one branch meeting its limit suffices at a tie). In particular:

| What is held fixed | (a,b) using full heights | Sharp max area error | Axes that change |
|---|---:|---:|---|
| Actual widths and actual heights modulo 2 | (2,2) | 6,930 | Height |
| Published first bits: width and half-height modulo 2 | (2,4) | 7,920 | Width |
| Published second-bit words: width and half-height modulo 4 | (4,8) | 15,840 | Width |
| First exact tie of the two axes | (7,8) | 27,720 | Either or both |

All the displayed examples have realizations with nonsquare, pairwise noncongruent tiles. For the published first bits, exactly **two** distinct layouts reach the threshold: shift the two vertical cuts at 5,376 and 7,168 together by +2 or −2, changing tiles {19,21,23,24}. At (a,b)=(7,8) exactly **eight** distinct layouts reach the threshold: combine either direction or no change on these two coupled vertical cuts, with either direction or no change on horizontal cut 7,890, omitting the unperturbed layout. The horizontal changes affect {10,12,18}, disjoint from the four width-changing tiles. The marked first-bit constraint therefore changes not only the error threshold but the axis on which a smallest perturbation occurs.

## Why the cuts decouple up through the winning threshold

Put Δw=w'−w, Δh=h'−h. Orthogonality of the contact cut and flow gives Σ_i Δw_iΔh_i=0. If there is a simultaneous same-sign change, then for those two dimensions its absolute area error is at least a h_i+b w_i−ab. For two decreases this follows by monotonicity on positive sides, and is relevant only if w_i>a and h_i>b. For two increases the stronger bound a h_i+b w_i+ab applies.

On a winning width branch b≥8a/7. For two decreases replace b by its lower bound in a h_i+b(w_i−a); the multiplier w_i−a is positive. This gives a lower bound a(7h_i+8w_i−8a)/7. For two increases the same lower bound follows directly (the replacement after dropping +ab uses w_i>0). Similarly, on a winning height branch a≥7b/8, the lower bound is b(7h_i+8w_i−7b)/8. In the fixture min_i(7h_i+8w_i)=44,604, attained at tile 19. In either stated range the result is strictly larger than the corresponding winning threshold. Thus under or at that threshold every product Δw_iΔh_i is nonpositive, and their vanishing sum forces each to be zero. This proof works even if the losing-axis modulus is too large for a one-step positive perturbation.

For a width change, the area error on its edge is then the original height times the width change, at least a times its height. Form the graph of vertical cuts with the edges whose original heights exceed E/a. The width change is zero on these edges, so its coordinate change is constant on each component; every component touching a pinned outside boundary has change zero. The first free component is exactly {5376,7168} at E/a=3960. In the corresponding horizontal graph the first free component is {7890} at E/b=3465. This proves the lower bound and forces exactly the stated small-threshold layouts; at equality each winning free component has an incident edge of threshold weight, so it may move only by zero or a single step of its modulus. One admissible width move translates the free component to the right by a≤1511; one admissible height move translates its vertex down by b≤959. In those ranges the coordinate orders stay strict, so increasing piecewise-linear axis reparameterizations give actual rectangular tilings. The general frontier is over positive integer layouts (the finite examples above additionally pass the nonsquare and noncongruence checks).

A consequence on the whole dyadic ladder: to preserve width and half-height modulo 2^s, the moduli are a=2^s,b=2^(s+1). For s=0,…,10 the sharp error is 3960·2^s and the same four tiles support a strict realization at equality. This is the geometric price of holding the side mark fixed, not the [fault-tolerant cost of querying that mark](https://github.com/eliottcassidy2000/abstract-structures/blob/13a13cf7530bb171e61fe7de2fb6e2dbab0b98af/research/mondrian-24-joint-two-bit-certification-exact-fault-banks.md). The [24 atlas](https://github.com/eliottcassidy2000/numerology/blob/main/24/structural-atlas.md) distinguishes the tiling's 24 labels from the 24-cell's regular group action; here a two-vertex contact component, not a 24-fold symmetry, sets the minimum.

## Compact integer replay

```js
const H=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]],V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]];
const W=V.map(([x,y])=>y-x),L=H.map(([x,y])=>y-x);
const A=8870400;
if(Math.min(...W.map((w,i)=>8*w+7*L[i]))!==44604)throw Error("mixed bound");
function free(G,weights,t){
 const C=[...new Set(G.flat())].sort((a,b)=>a-b),F=new Set([C[0],C.at(-1)]);
 for(let j=0;j<C.length;j++)for(let i=0;i<G.length;i++){
  const [a,b]=G[i];if(weights[i]>t&&(F.has(a)||F.has(b))){F.add(a);F.add(b);}
 }
 return C.filter(a=>!F.has(a)).join();
}
if(free(V,L,3959)||free(V,L,3960)!=="5376,7168"||
   free(H,W,3464)||free(H,W,3465)!=="7890")throw Error("free components");
function move(dx,dy){
 const X=V.map(e=>e.map(x=>[5376,7168].includes(x)?x+dx:x));
 const Y=H.map(e=>e.map(y=>y===7890?y+dy:y));
 for(const [P,Q] of [[V,X],[H,Y]]){
  const T=new Map(P.flat().map((x,i)=>[x,Q.flat()[i]]));
  const z=[...T.keys()].sort((a,b)=>a-b).map(x=>T.get(x));
  if(z.some((v,i)=>i&&v<=z[i-1]))throw Error("order");
 }
 const w=X.map(([a,b])=>b-a),h=Y.map(([a,b])=>b-a);
 if(w.some((v,i)=>v===h[i])||new Set(w.map((v,i)=>[v,h[i]].sort((a,b)=>a-b).join())).size!==24)
  throw Error("shape");
 return Math.max(...w.map((w,i)=>Math.abs(w*h[i]-A)));
}
for(let s=0;s<=10;s++)if(move(2**s,0)!==3960*2**s)throw Error("dyadic");
for(const a of [-2,2])if(move(a,0)!==7920)throw Error("parity");
for(const a of [-7,0,7])for(const b of [-8,0,8])
 if(move(a,b)!==(a||b?27720:0))throw Error("axis tie");
```

The result fixes the contact diagram and the outside dimensions. It does not vary the diagram, certify arbitrary local lifts, or make a statement about a global minimum number of pieces.
