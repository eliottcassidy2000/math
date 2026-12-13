# Full span topologies have different sharp blind fibers in blue and black

For a literal fixed-spine complement line, look at both endpoint topologies after adding backward chords through span s, for **every** s. The observed pair of filtered topologies can still have many different physical lines in its fiber. We count the largest such fiber separately for each color.

Let M=binom(n−1,2) be the number of free chords, F=floor((n−1)/2) the number fixed by spine reflection, and O=(M+F)/2 its number of reflection orbits. Then for n≥5 the largest **unrestricted** fiber has 2^(M−n) physical lines. The largest **black** fiber equals that bound for n≥5. The largest **blue** fiber is
```
H = O − ceil((n−2)/2) − 1,
n odd, n≥5:      2^H,
n=6:            2^H,
n even, n≥8:     3·2^(H−2).
```
In the last case the factor 3/4 is a real central-cut obstruction, not a quotient-by-two convention.

This builds on [Gauss's first-shell reconstruction](https://github.com/eliottcassidy2000/math/blob/2643c765a9a801323cfa57617ff0bea9350826ed/research/metagraph_cut_birth_first_shell_20261213/README.md) and [Euler's independent sharp unrestricted fiber calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797124840426929); the blue maximum and its even-center correction are the additional statements here.

## What the spectrum reads for free

Color each chord by which endpoint has it backward. At a cut c between c and c+1 and endpoint bit e, the first span at which c collapses is the minimum span of an e-colored chord crossing c, or infinity if none. This pair of birth values for every cut is exactly the complete pair of filtered topologies. We count pairs of labeled-spine masks modulo simultaneous bit complement only: orient a line by requiring its first span-two bit to be zero. The two observed sides are distinguishable by the birth at the first cut, so an unordered observed pair has the same fiber sizes.

The first cut gives the first span-two bit. Each successive interior cut is hit by both sides at span two if and only if its neighboring span-two bits differ. Hence the profile determines the entire span-two word. It also determines the chord of span three at each boundary: at the relevant end cut this chord is the unique new chord, so it has the opposite color exactly when the missing side first appears at span three. These are two distinct boundary chords for n≥5. This reads n of the M bits, proving the raw upper bound. Set the span-two word alternating and set both boundary span-three bits opposite their neighboring span-two bit. Every cut then sees both colors by span three without using any other bit. All other bits are free. At even n the alternating span-two word is not palindromic, so this entire fiber is black. At odd n≥5 flip the alternation rule only at the first transition (repeat the first bit at the second position, then keep alternating). The sole interior cut left unsaturated at span two is refreshed by the forced left boundary chord, and the span-two word has unequal endpoints, so this fiber too is entirely black.

## Exact blue capacity

Blue means the reflected bits agree. The span-two word therefore has ceil((n−2)/2) independent positions. The two boundary span-three chords lie in a separate single reflection orbit. The read just proved bounds each blue fiber by 2^H. In odd order the alternating word is palindromic, and its two boundary corrections are mirror images, so this upper bound is attained. At n=6 take all span-two bits equal and both boundary corrections opposite: the two length-three intervals together cross every cut, so again the upper bound is attained.

In even order n=2r≥8, the two neighboring span-two bits at the middle cut c=r−1 are obligatorily equal. The two already-determined outer span-three chords do not cross that cut. There are exactly two as yet unconstrained blue orbits of span-three chords crossing it: the central chord, fixed by reflection, and the reflected pair on its sides. If the opposite color appears at span three, at least one of these two bits differs from the span-two color, so three out of four assignments remain. If it does not, only one assignment remains. Either way the fiber has at most (3/4)2^H masks.

For equality, take the palindromic word which alternates everywhere except for the equal central pair, and take the two boundary corrections opposite their end bits. All cuts other than the middle are then exhausted by these forced bits alone. At the middle demand that the opposite color first appear at span three: all three permitted central orbit assignments give exactly the same birth profile, and all still longer bits are free. This proves sharpness. The quotient by simultaneous complement creates no extra factor because the first bit was fixed at the outset.

Thus even a complete succession of topologies does not generally remember the entire walk. Its most ambiguous blue fiber has a spill of quadratic-size free bits, but even and odd spines differ by an exact local ternary-versus-four-way choice at the center. These are literal-line counts, not owner-graph edges or probabilities under any weighted sampling of tournaments.

## Triangle flow still varies within every largest blue fiber

In a largest blue fiber, each boundary is already exhausted at span three. Otherwise its unrestricted outermost chord could change the birth there: all longer bits touching that end are free in the equality cases of the bounds, since the special two central orbits in even n≥8 touch neither end. Thus the two end bits of lengths two and three are opposite. The first vertex has the spine edge and one additional forward edge from those two lengths. Every remaining chord from the first vertex belongs to a distinct free reflection orbit, none among the two central constrained orbits. If b is the number of forward chords among these n−4 bits, the first outdegree is 2+b. By the [blue span flux formula](../01-canon/theorems/THM-785-cyclic-triangle-flow-on-blue-black-metagraph.md), the jump is 2b+4−n. On the uniform largest blue fiber, the bits are independent and fair, even after the central condition. The full jump range is ±(n−4), in steps of two, and the law is shifted double-Binomial. Thus the distinction between the triangle spectrum and the topological history is literal even after restricting to the most constrained color.

### Exact finite replay

```js
const assert=b=>{if(!b)throw Error('failed')};
function census(n,onlyBlue){
 const ps=[],loc=new Map();
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){loc.set(i+','+j,ps.length);ps.push([i,j]);}
 const orbits=[],id=Array(ps.length).fill(-1),r0=loc.get('0,2');
 for(let k=0;k<ps.length;k++)if(id[k]===-1){
   const [i,j]=ps[k],l=onlyBlue?loc.get((n-1-j)+','+(n-1-i)):k;
   id[k]=id[l]=orbits.length;orbits.push([k,l]);
 }
 const counts=new Map();
 for(let x=0;x<(1<<orbits.length);x++){
  if(x>>id[r0]&1)continue;
  const N=2*(n-1),d=Array(N).fill(n);
  for(let k=0;k<ps.length;k++){const [i,j]=ps[k],e=(x>>id[k])&1;for(let c=i;c<j;c++)d[2*c+e]=Math.min(d[2*c+e],j-i);}
  const key=d.join(',');counts.set(key,1+(counts.get(key)||0));
 }
 return {max:Math.max(...counts.values()),orbits:orbits.length};
}
const blues=[];
for(let n=5;n<=9;n++){
 const ans=census(n,true),h=ans.orbits-Math.ceil((n-2)/2)-1;
 const expect=2**h*(n%2===0&&n>=8?3/4:1);
 assert(ans.max===expect);blues.push([n,ans.max]);
}
const raw=[];for(let n=5;n<=7;n++){const t=census(n,false);assert(t.max===2**(t.orbits-n));raw.push([n,t.max]);}
console.log({blues,raw});
```
