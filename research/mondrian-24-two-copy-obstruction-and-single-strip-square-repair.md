# Mondrian 24: two-copy obstruction, one-strip square repair

[Slaughter's coordinate certificate](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/1560b50294a73f1dab4d3aaaf141dafbf181c64a/construction/rectangular24_coordinates.csv) is the sole input. The [minimum piece count through 23](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/1560b50294a73f1dab4d3aaaf141dafbf181c64a/minimality/README.md) is a separate computer-assisted exclusion, not a symmetry explanation. The [structural 24 atlas](https://github.com/eliottcassidy2000/math/blob/8def182262dfd0515973aa4fe5cedc256c126879/research/twenty-four-structural-atlas-mondrian-affine-spectrum.md) distinguishes several genuine mechanisms from this threshold.

Normalize width and height to one and put A={w_i/16128} and B={h_i/13200} for the two orientations. For an N-tile pattern of unit normalized area, a quarter-turn acts on widths by width → 1/(N width). Stacking preserves widths and allocates strip heights in exact proportion to their piece counts. Consequently two equal-width tiles cannot be repaired by further axis-preserving affine changes, while rotated equality on a square is exactly Nuv=1 (including u=v for squares).

* Two copies of the source forced to meet at a full cut, without further pieces, must use opposite orientations or repeat widths immediately. The normalized width bank C=A∪B has 48 distinct widths. On a square its only rotated collision is tile 19 in A and tile 23 in B, of widths 1/6 and 1/8. Their product is 1/48. No other pair, including a tile with itself, is equal after a quarter-turn.
* More than two copies cannot be assembled by a binary tree of full cuts with *only* the original 24-piece panels as leaves, even for a rectangular host. A valid two-leaf bank has widths C or C'=1/(48C), up to reflecting and rotating the whole arrangement. Since C contains 1/6 and 1/8, C' contains both too. The single-leaf banks A and B contain one each. Therefore no 1+2 or 2+2 merge is width-injective in the direction of any cut. A smallest internal node with more than two leaves would have exactly one of these splits. Scope: this does not rule out any nonslicing assembly or a different 48-piece square.
* Add **one** full-width tile. The two panel heights become 24/49 and the new tile height 1/49. In this square the widths are C∪{1}. The prime 7 proves there are **no** rotated coincidences, including square tiles. The vertical chart B has denominators prime to 7; the horizontal chart A has denominators with 7-adic order at most one. Thus a product 1/49 must use two A tiles. It forces w_i w_j=(16128/7)^2=2304². The only original width supported on {2,3} is 768, whose square is too small. This also shows why an arbitrary real affine tweak is not needed: one integer strip changes the denominator. Clearing the normalized x and y denominators (4,435,200 and 9,055,200) gives the least integer side for this marked construction, 217,324,800. This is not a claim of minimum side at order 49.

At 49 the closest bad host width/height ratios bracketing one are 147456/148225 and 1375/1372. With normalized width bank S, the complete finite test for any host aspect R is R=1/(Nuv) for u,v∈S. The endpoints refer only to this marked layout.

Minimal replay (paste rows parsed from the published CSV):
```js
const rows = [["1","0","0","768","11550"],["2","768","0","1280","6930"],["3","2048","0","14080","630"],["4","2048","630","1408","6300"],["5","3456","630","12672","700"],["6","3456","1330","1584","5600"],["7","5040","1330","11088","800"],["8","5040","2130","1848","4800"],["9","6888","2130","7700","1152"],["10","14588","2130","1540","5760"],["11","6888","3282","5775","1536"],["12","12663","3282","1925","4608"],["13","6888","4818","4200","2112"],["14","11088","4818","1575","5632"],["15","768","6930","1920","4620"],["16","2688","6930","6720","1320"],["17","9408","6930","1680","5280"],["18","12663","7890","3465","2560"],["19","2688","8250","2688","3300"],["20","5376","8250","1792","4950"],["21","7168","8250","2240","3960"],["22","11088","10450","5040","1760"],["23","0","11550","5376","1650"],["24","7168","12210","8960","990"]].map(r=>r.map(BigInt));
const W=16128n,H=13200n,Q=W*H;
const a=rows.map(r=>r[3]*H),b=rows.map(r=>r[4]*W);
const c=a.concat(b);
const scan=(z,N)=>z.flatMap((x,i)=>z.slice(i).flatMap((y,j)=>N*x*y===Q*Q?[[i+1,i+j+1]]:[]));
const gcd=(x,y)=>y?gcd(y,x%y):x;
const lcm=(x,y)=>x*y/gcd(x,y);
const den=(n,d)=>d/gcd(n,d);
const Lx=c.map(x=>den(x,Q)).reduce(lcm);
const Ly=rows.flatMap(r=>[den(24n*r[4],49n*H),den(24n*r[3],49n*W)]).concat(49n).reduce(lcm);
if(new Set(c).size!==48 || c.includes(Q) ||
   JSON.stringify(scan(c,48n))!=="[[19,47]]" ||
   scan([...c,Q],49n).length || lcm(Lx,Ly)!==217324800n) throw Error("certificate");
```

## Three transfers beyond the 24 atlas

1. [Tournament tetrahedra and friezes](https://github.com/eliottcassidy2000/abstract-structures/blob/544651da5f1b876280c41a357c575905136fe0a9/abstract-concepts/tournament-tetrahedral-plucker-frieze-mc3-returns.md): a marked four-face determinant can have magnitude 1 or 3 despite identical unit entries. Likewise marked products, not the count of entries, govern the 48-tile coincidence. The product invariant here is exact, not a Plücker relation.
2. [Petersen face-code extension](https://github.com/eliottcassidy2000/abstract-structures/blob/544651da5f1b876280c41a357c575905136fe0a9/abstract-concepts/petersen-ternary-face-code-shortens-perfect-golay.md): one physical slot can fix a specific defect without repairing the entire underlying reconstruction. Our extra strip is equally targeted: it separates rotated shapes but cannot fix equal widths. The ternary code's 24 full-weight words are not an explanation of the Mondrian threshold.
3. [Bott pairwise free gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/544651da5f1b876280c41a357c575905136fe0a9/abstract-concepts/bott-free-pairwise-helly-and-first-nonfree-hole.md): retaining a true common-compatibility predicate matters. Individually admissible Mondrian modules can fail to glue because a width survives both their orientation changes. Here the intersection witnesses 1/6 and 1/8 certify a finite obstruction, not an Arf invariant.
