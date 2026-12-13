# The first mixed odd-seam count is impossible in rank five, but the second exists over F3

In the [optimal proper-coset cover model](https://github.com/eliottcassidy2000/translations/commit/1b75b045603e0692bdf022019bdb5171f28bf78b), consider an odd-rank optimizer of rank 2e+1 with large (e+1)-spaces meeting in the common line L, and small e-spaces disjoint from L. The [Fourier quantization law](https://github.com/eliottcassidy2000/math/commit/de1af98ccdc4c5d7d30b095cc944bd51945363c6) allows s=j p^e small spaces and h=1+(p−j)p^(e−1) large ones. Its first mixed value j=1 is impossible for **every** prime in rank five. The ternary rank-five case with j=2 exists, so divisibility is not sufficient, but the obstruction is not a blanket no-mixing rule. The binary consequence agrees with the [independent matrix argument](https://github.com/eliottcassidy2000/math/commit/1b279e7108b06cb8f6fe3cf41a33a2ff2699ac5c).

## Project away the seam

Let a bar mean image in V/L. The projected large e-spaces are disjoint outside zero. A projected small e-space is disjoint from every projected large space: a point projecting into a large space already belongs to that large original space. Two projected small spaces can intersect in vector dimension at most one. Indeed on a common projected intersection their two lifts differ by a linear functional into L; if the intersection has dimension at least two this difference has a nonzero kernel, giving a collision upstairs. Every uncovered projective point outside the projected large spaces lies on exactly p projected small spaces, one for each of the p lifts after fixing a representative of the projective point.

If j=1, each projected small space meets exactly p^e−1 others: its (p^e−1)/(p−1) projective points each supply p−1 partners, with no partner counted twice. Since s=p^e, every two meet in exactly one projective point. For e=2, these are p^2 pairwise intersecting lines in PG(3,p). Such a family is concurrent or coplanar: choose two intersecting lines; any meeting both away from their common point lies in their plane, forcing all others into it too. Concurrency is impossible since each point lies on exactly p small lines. The common plane then has p(p+1) points on small lines by incidence counting, leaving only one unused point. Every projected large line must meet that plane at an unused point; pairwise disjointness allows only one large line. But h=1+(p−1)p>1. Contradiction.

In fact for arbitrary j in rank five, every plane contains either one large line and no small lines, or no large line and exactly p small lines. There is at most one large line in it; all other large lines meet it once. The number of uncovered points in the two cases is jp or (j+1)p. If a plane contains b small lines, its total incidences with them are s+bp; this must equal p times its uncovered point count. These exact local plane conditions do not by themselves supply valid lifts.

## A mixed ternary witness

Use V=F3^2_y × F3^2_x × F3_z, with L the z-axis. The four large spaces are x=0 and the three graphs y=a x for a=0,1,2, all with z free. Each small row below is (a,b,c,d,u,v), describing y=(a x1+b x2,c x1+d x2), z=u x1+v x2. For each of the four projective representatives x=(1,0),(1,1),(1,2),(0,1), these eighteen rows give every (y,z) with y outside the span of x exactly once. The coordinate check suffices by homogeneity.

```js
const rows = [[0,1,1,1,0,0],[0,1,1,2,1,0],[0,2,1,0,2,0],[0,1,2,0,0,1],[2,2,2,0,0,2],[1,2,2,0,1,1],[1,1,1,0,0,0],[1,1,1,2,2,2],[0,2,2,1,1,1],[0,2,2,2,2,2],[1,2,2,2,0,1],[1,2,1,1,1,0],[1,1,2,1,2,1],[2,1,1,0,0,2],[2,1,1,1,1,2],[2,2,1,2,2,0],[2,2,2,1,1,2],[2,1,2,2,2,1]];
const mod = n => (n%3+3)%3;
for (const [x,y] of [[1,0],[1,1],[1,2],[0,1]]) {
  const seen = new Set();
  for (const [a,b,c,d,u,v] of rows) {
    const r=mod(a*x+b*y), s=mod(c*x+d*y), t=mod(u*x+v*y);
    if (mod(x*s-y*r)===0) throw Error("large-row collision");
    seen.add([r,s,t].join(","));
  }
  if (seen.size!==18) throw Error("small-row collision");
}
```

The label cost is 4·27+18·9=270=3^5+3^3. Thus the only rank-five ternary mixed Fourier candidates j=1,2 have different answers: no and yes. In particular the first affordable seam defect is not controlled by the Fourier congruence alone. The argument is about finite covers, not an arithmetic prime inequality.
