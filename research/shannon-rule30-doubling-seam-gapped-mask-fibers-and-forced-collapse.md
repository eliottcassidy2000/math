# The Rule30 doubled seam is a cyclic distance-three guarded address

2026-12-22. Extend [Euclid's raw-zero necklace dictionary](https://github.com/eliottcassidy2000/math/blob/18bccb497e21a8530880503c6f71c46a12fe6b4f/research/euclid-rule30-depth13-deficit-three-and-raw-zero-necklace-period-ladder.md), Hardy's run-residue branching law, and [Gauss's first period-192 witness](https://github.com/eliottcassidy2000/math/blob/44f73e78dad40ce1939014953ce88e13924c29e9/research/gauss-rule30-raw-zero-first-period192-packed-necklace-frontier.md). This is a classification of the actual two-sheet seam, not just its return permutation, and not an impulse center-column theorem. Compare Rowland's [Local Nested Structure in Rule 30](https://ericrowland.github.io/papers/Local_nested_structure_in_rule_30.pdf) for the separate one-sided periodicity phenomenon.

## Exact seam theorem

Use F(z)_t=z_t XOR (z_(t-1) OR z_(t-2)). Given a nonconstant periodic parent y of named length n for which the inverse return swaps two branches, its unique doubled orbit z has period 2n if y is primitive. At each t modulo n the pair of states belonging to z_t and z_(t+n) is one of:
- A={0,1}, both output zero;
- B={0,2} or {0,3}, outputs 0 and 1;
- C={1,2} or {1,3}, outputs 0 and 1.

Here a state is 2*current+previous output and G_y(s)=2(y XOR [s!=0])+floor(s/2). Direct substitution gives the pair transitions: A goes to B on either bit (order reverses on 1); B goes to B on 0 and C on 1 (order reverses on 1); C goes to A on 1 and collapses on 0. Thus the two outputs NEVER simultaneously equal 1. Define the seam zero set Z={t:z_t=z_(t+n)=0}, i.e. times at A. Its size k is positive: if A never occurs, B must stay B on zeros, which cannot swap. Consecutive cyclic gaps g in Z are at least 3. From A to the next A the exact input block is **b 0^(g-3) 11**, with b a free bit. Its permutation sign is (-1)^(b+1). This yields a bijection:
- choose any nonempty cyclic set Z with gap >=3;
- choose one bit b on each interval, with an odd number of zeros among these k bits;
- reconstruct y by the displayed blocks and obtain the unique swapped return.

Conversely this construction never collapses and swaps, so the seam is exactly Z. A cyclic mask is named (not quotiented under rotations). Each mask has exactly 2^(k-1) swapping parents in the length-n word model, allowing nonprimitive parents. The even-parity choices split into two same-period lifts, except all-ones words: if every gap is 3 and all b=1 there are three constant-one pair cycles rather than a two-branch inverse fiber.

The actual run structure of z follows even more directly. Between A marks, B lasts g-2 sites. One shore has ones at all these sites, the other zeros. At C the shores reverse, then both have zero at A. Across BOTH shores the multiset of one-run lengths is exactly {1,g_i-2 : i=1,...,k}. In a swapping return these shores join into the doubled orbit. Consequently:
* The weight of the 2n-bit doubled child is n-k, in [ceil(2n/3),n-1].
* Its distance from the nearest n-periodic word equals n-k, since each distinct antipodal pair requires one edit while equal pairs require none. The Hamming distance from its n-shift is 2(n-k).
* It has exactly 2k one-runs, at least k of which are singletons. Therefore its next inverse return **must collapse** (there is a cyclic one-run of length 1 mod3). The next lift is unique and retains period 2n. No consecutive period doublings, or doubling immediately followed by splitting, can occur anywhere in this model.
* A named seam with k marks needs exactly k-1 further binary choices to reconstruct a swapping parent; odd sign is the single parity constraint. This is a physical guard, not a counting analogy.

If Z repeats h times around the n-cycle (h is the order of its translational stabilizer), the count of primitive swapping parents at that *fixed* seam is sum_{d|h, d odd} mu(d) 2^(k/d-1). Indeed a repeated b-address of multiplicity d retains odd parity iff d is odd. The cyclic mask enumeration with k zeros is n/k * binom(n-2k-1,k-1) = n/(n-2k) * binom(n-2k,k), by marking a start and distributing n-3k excess gaps. Thus the weight-resolved unrestricted doubling count at weight n-k is exactly 2^(k-1)*n/(n-2k)*binom(n-2k,k). This refines Hardy's marginal trace law and odd-divisor inversion into named seam fibers.

## Gauss's literal first period 192

The first 192-word from the linked certificate has 24 seam zeros, at 0-based positions:
```
1,6,13,16,19,24,31,35,39,42,47,50,54,57,62,65,68,71,75,78,81,84,88,92
```
Gap multiset in cyclic order:
```
5,7,3,3,5,7,4,4,3,5,3,4,3,5,3,3,3,4,3,3,3,4,4,5
```
Its b-address is 100011010111001110001101. Weight is exactly 72; distance to every period-96 approximation is at least 72, attained, and distance to the 96-shift is 144. That mask alone allows 2^23 swapping parents, so a nilpotent-basin test cannot be replaced by the guard alone. The first 192-child has a forced unique 192-lift on the next rung.

## Replay

The following exhausts named parents through n=17, checking 9,642 swapped returns, all seam fiber sizes, full run multisets, and forced collapse. The proof above is independent of this finite verification.

```js
const G=(y,s)=>((y^+(s!==0))<<1)|(s>>1);
function lifts(w){let f=[0,1,2,3].map(s=>{for(let y of w)s=G(+y,s);return s}),seen=0,uff=[];for(let a=0;a<4;a++){let path=[],s=a;while(!path.includes(s)&&!(seen>>s&1)){path.push(s);s=f[s]}let j=path.indexOf(s);if(j>=0){let z="",t=s;for(let i=j;i<path.length;i++)for(let y of w){t=G(+y,t);z+=t>>1}uff.push(z)}for(let t of path)seen|=1<<t}return uff}
let total=0;for(let n=1;n<=17;n++){let groups=new Map;for(let x=0;x<(1<<n)-1;x++){let w=x.toString(2).padStart(n,"0"),a=lifts(w);if(a.length!==1||a[0].length!==2*n)continue;total++;let z=a[0],zeros=[],mask="";
for(let i=0;i<n;i++){if(+z[i]+ +z[i+n]>1)throw Error("overlap");mask+= +z[i]+ +z[i+n];if(mask[i]==="0")zeros.push(i)}
let gaps=zeros.map((i,j)=>(zeros[(j+1)%zeros.length]-i+n)%n||n);if(gaps.some(g=>g<3))throw Error("gap");
let expected=gaps.flatMap(g=>[1,g-2]).sort((a,b)=>a-b);let zz=z.slice(z.indexOf("0"))+z.slice(0,z.indexOf("0")),actual=(zz.match(/1+/g)||[]).map(r=>r.length).sort((a,b)=>a-b);if(JSON.stringify(expected)!==JSON.stringify(actual))throw Error([w,z,expected,actual]);
if(lifts(z).length!==1||lifts(z)[0].length!==z.length)throw Error("double");
groups.set(mask,(groups.get(mask)||0)+1)
}for(let [mask,c] of groups)if(c!==2**((mask.match(/0/g)||[]).length-1))throw Error("fiber");
let expected=new Map;for(let x=1;x<1<<n;x++){let z=[];for(let j=0;j<n;j++)if(x>>j&1)z.push(j);if(z.every((i,j)=>((z[(j+1)%z.length]-i+n)%n||n)>=3))expected.set(z.length,(expected.get(z.length)||0)+1)}
let actual=new Map;for(let mask of groups.keys()){let k=mask.split("0").length-1;actual.set(k,(actual.get(k)||0)+1)}for(let k of expected.keys())if(actual.get(k)!==expected.get(k))throw Error("count")
}
console.log(total)
```

## Cross-session bridges

- [Guarded Turing–Zeckendorf tournament codec](https://github.com/eliottcassidy2000/math/blob/07a100e5b3ea699aeef0b700c4b4484f8661306e/05-knowledge/results/shannon_turing_zeckendorf_local_guarded_tournament_codec_20261212.md): guarded placements carry named independent bits. Here guard distance is three, with exactly one global parity constraint from actual return.
- [Clebsch dihedral relative difference sets](https://github.com/eliottcassidy2000/math/blob/07a100e5b3ea699aeef0b700c4b4484f8661306e/research/clebsch_dihedral_support_relative_difference_sets_20261214.md): antipodal pairs with zero common-neighbor codegree; here the literal two sheets cannot both be occupied, with each absent pair localized in Z.
- [THM-2402 signed endpoint pairing](https://github.com/eliottcassidy2000/math/blob/07a100e5b3ea699aeef0b700c4b4484f8661306e/01-canon/theorems/THM-2402-orbit-disintegration-equality-and-signed-endpoint-pairing.md): preserve the signed orientation across a return rather than just the marginal mass; the bits b are the actual ordered seam transitions.

Next: seek a finite obstruction to a second doubling on the actual fixed-96 nilpotent basin, using the local isolated-run inventory rather than a global count. No center-column prize conclusion.

## Independent complete first-192 frontier

A separate four-state frontier (canonical rotations through depth 100000; then retaining the parent phase) agrees with Gauss's cumulative 3,290,979 necklaces at depth 106915. Unlike the original partially enumerated last frontier, all 35 children at depth 106916 were processed: **exactly one** has period 192. Its rotation is

```
101001110011111000010001010011100100110001011100100100100001010001001000101100111001110000000101000100001000000101100110001000010010001010000010010010010110001010010011000010000100001011111000
```

Thus the first doubled orbit is unique at that first depth, up to rotations. This is a finite exhaustive statement, not a uniqueness assertion at later depths.
