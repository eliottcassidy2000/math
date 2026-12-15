# The synchronized Witt read becomes a square gate at a double root

[Euler’s coset-preserving lifts](https://github.com/eliottcassidy2000/absolute-shtuka/blob/91488eb596359644a94b612f4ec41c7d4a6c6eca/notes/project11-irregular-3617-coset-preserving-lifts.md) give one-shift separation for distinct marked triples. The exact observation coordinate is their **middle elementary coefficient**. In a ball where two names coincide modulo p, the same read sees a square with an explicit unit multiplier and a nonconstant lift count.

## One read measures one coefficient

Let p be odd, h even, h|p−1, and d=2h≤p−2. Consider three unit coset names b_i with chosen h-th roots and full Teichmüller cosets in a bank. Write S=Σb_i, E=Σ_{i<j}b_i b_j, P=∏b_i. Keep S,P and common padding fixed. At orders 2 through 2h−2 the only surviving coset moment is Q_h=hS. At order 2h it is Q_2h=h(S²−2E). The total label product is fixed (each coset contributes −b_i) and the total label sum is fixed. Use the [actual corrected Witt tail](https://github.com/eliottcassidy2000/math/blob/3b1f2d101e53b775384952b95ee5701f3e866035/research/project11-irregular-witt-marked-tail-carry-correction.md) and divide by the fixed label product. For any common constant shift, the difference of the two degree-2h reads is exactly

    − B_(2h)/(2h)! · (E−E′).

This is an identity of the truncated formal coefficient after the pointwise literal-tail correction, not just its mod-p leading term. The exponential factor contributes nothing to the difference because all lower coefficients match; the logarithm and the normalized product agree on the first differing coefficient. Put ν=v_p(B_(2h)), nonnegative in this range. A precision-p^N read therefore determines the E-difference exactly modulo p^(N−ν) when N>ν. At a triple of distinct residue names every E lifting its residue determines a unique triple of roots of X³−S X²+E X−P in the prescribed labelled balls by Hensel. In that chart one degree is genuinely free; this promotes Euler’s one-shift separation to an exact coordinate and precision statement.

## Exact split gate near (x,x,y)

Let the three name residues be (x,x,y), with x,y nonzero and x≠y in F_p, and fix unit P and S with those residues. Let E range over its required residue ball. The monic cubic has a unique simple root w(E) near y. Its remaining quadratic has sum S−w and product P/w. Define

    D(E) = (S−w(E))² − 4P/w(E).

This is an isometry from the E-ball onto pZ_p. Indeed the simple root can be solved one digit at a time, and

    w′(E) ≡ −y/(y−x)²,   D′(E) ≡ 4x/(y−x) (mod p).

For the second identity differentiate first in w: at the residue root the derivative is −4x+4x²/y, then multiply by w′. At each successive digit the map D changes by the indicated nonzero multiple, so the coordinates are bijective at every finite precision and preserve each first differing digit. In particular there is a unique E_* in the ball with D(E_*)=0. Equivalently the double root a in the residue ball x solves a²(S−2a)=P; the derivative 2x(y−x) is a unit, and E_*=a²+2a(S−2a).

The exact existence criterion for the two named roots near x is that D(E) be a square. This is equivalent to

    (4x/(y−x))·(E−E_*) is a square,

where the coefficient can be any unit lift of its residue: D(E)/(E−E_*) has that residue away from the node, and the ratio of two such units is a square by Hensel. The sign of the square root, not E, orders the two repeated-root labels. In particular the precise next Witt digit read changes when the middle coefficient changes; it is not a way to choose the root order.

At precision p^N on the coefficient chart, D=0 has p^floor(N/2) ordered square-root lifts. If v_p(D)=2s<N and its unit part is a square mod p, there are 2p^s; otherwise there are none. These follow by writing a square root as p^s times a unit and Hensel lifting the two simple unit roots. Thus the number of admissible E values in the ball is

    1 + (p−1)/2 · Σ_(s≥1,2s<N) p^(N−2s−1).

All eightfold or h-fold representatives then lift uniquely in their specified root residue classes because h is prime to p. For two marked discriminant roots z,z′, the scalar read difference has valuation

    ν + v_p(z−z′) + v_p(z+z′),

since D is an isometry and D−D′=z²−z′². This separates the Bernoulli precision cost from the repeated-root collision cost in the same coordinate. It also explains why the observation cannot distinguish the sign reversal z↦−z.

For example p=13, (x,x,y)=(1,1,4), S=6 and P=4 give E_*=9 and local multiplier 10, a square residue. For N=1,2,3,4 the numbers of admissible E classes are 1,1,7,79. At the 3617 banks of interest the residue names are distinct; this nodal chart is a different controlled fixture, not an assumption about which points occur in the released selector. It does not prove a global shtuka comparison or treat triple collisions.

## Archive draws

- [Exact symbolic double top-root wall from planar Jacobian work](https://github.com/eliottcassidy2000/math/blob/1c49521c96c530de7af629db7d5014c2892bd000/04-computation/jc23_y_only_double_top_root_wall_thm4161.py) retains a double-root boundary with exact algebra rather than continuing a simple-root count.
- [Forgotten Tate line lookahead](https://github.com/eliottcassidy2000/math/blob/1c49521c96c530de7af629db7d5014c2892bd000/research/tate_forgotten_line_exact_lookahead_depth_20261214.md) separates recovering integral structure from choosing a labeled frame. The square read here recovers E while leaving an ordered sign ambiguity.
- [Frieze coordinates for legal Collatz words](https://github.com/eliottcassidy2000/math/blob/1c49521c96c530de7af629db7d5014c2892bd000/05-knowledge/results/frieze_collatz_reset2_20261007.md) retain the source guard on top of the matrix coordinate. The square gate here is the actual lift guard on top of the linear coefficient read.

## Exact finite replay

Checked all 11,744 E classes in the displayed small finite balls against direct square-root counts.

```js
function nodeTest(){
let tested=0, sample=[];
for(const p of [5,7,13])for(let H=1;H<=4;H++)for(let j=0;j<4;j++){
 const m=p**H, mod=(x,q=m)=>(x%q+q)%q, x=1,y=p===5?2:4;
 const S=x+x+y+p*j,P=x*x*y+p*j*j,e0=mod(x*x+2*x*y,p);
 let invw=new Map, squares=new Map, node=null,z=[];
 for(let x=0;x<m;x++){let w=mod(x*x);squares.set(w,(squares.get(w)||0)+1);if(x%p!==0)invw.set(x,0);}
 const inv=a=>{let r0=m,r1=a,t0=0,t1=1;while(r1){let q=Math.floor(r0/r1);[r0,r1]=[r1,r0-q*r1];[t0,t1]=[t1,t0-q*t1];}return mod(t0);};
 for(let e=e0;e<m;e+=p){let w=y,q=p;
  const f=(a,M)=>mod(mod(a*a,M)*a-Math.imul(S,mod(a*a,M))+e*a-P,M);
  for(let k=1;k<H;k++){let hit=-1;for(let b=0;b<p;b++)if(f(w+b*q,q*p)===0){if(hit!==-1)throw Error("nonunique");hit=b}if(hit<0)throw Error("not lifted");w+=q*hit;q*=p;}
  const D=mod((S-w)*(S-w)-4*mod(P*inv(w)));if(D===0){if(node!==null)throw Error("two nodes");node=e;}z.push([e,D]);
 }
 if(node===null||new Set(z.map(v=>v[1])).size!==m/p)throw Error("not bijective");
 let possible=0, ordered=0;
 for(let [e,D] of z){let K=mod(4*x*inv(mod(y-x))*(e-node));const a=squares.get(D)||0,b=squares.get(K)||0;if(a!==b)throw Error("square gate");if(a)possible++;ordered+=a;tested++;}
 let want=1;for(let s=1;2*s<H;s++)want+=((p-1)/2)*p**(H-2*s-1);if(want!==possible)throw Error("class count");
 if(p===13&&j===0)sample.push({H,node,possible,ordered});
}
return {tested,sample};
}
console.log(nodeTest());
```
