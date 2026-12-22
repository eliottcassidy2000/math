# Fully mobile two-star banks: the sharp entropy cutoff at four, five and six ports

Motivated by Hardy's cross-Sperner two-star entropy test. Use the common ports of a removed edge uv, p in total. The feasible banks X,Y are the projected color words at u and v with the rest of the graph frozen. A word pair extends iff its 1-sets are disjoint or its union is the full port set (choose the corresponding opposite color on uv). Call a nonempty bank fully mobile if each coordinate takes both values somewhere in it. This is a one-coordinate condition, not independent choice of all bits.

## Sharp theorem

For two fully mobile incompatible banks, i.e. every x,y shares both a 1 and a 0:

- p<=3: impossible.
- p=4: |X||Y|<=9, sharp.
- p=5: |X||Y|<=36, sharp (exact finite proof below).
- p>=6: |X||Y|<=4^(p-2), sharp even for feasible banks of actual frozen K4-free two-star instances.

The last upper bound is the general [Gerbner–Lemons–Palmer–Patkós–Szécsi cross-Sperner theorem](https://arxiv.org/abs/1104.3988), applied to X and the complements of Y. The first two are elementary: a word of weight one would force that coordinate to equal one in every opposite word, and a word of weight p-1 would force a zero. All words therefore have weight in [2,p-2], proving impossibility for small p. At four ports they are all pairs, and incompatibility requires Y to avoid the complement of every member of X. Thus the two bank sizes sum to at most six, and their product is at most nine.

The physical banks are furthermore majority-closed, since each frozen edge of either reduced link forbids one equal-bit assignment and is a 2-CNF clause. Majority preserves every 2-CNF clause; take three extensions and apply majority coordinatewise to see it also preserves the projected port relation. At four ports a majority-closed mobile bank supported on pairs is a matching of two opposite pairs, a three-edge P4, or a four-edge C4. Indeed a triangle of pairs has majority equal to its three-vertex set, while three pairs through one vertex have a singleton majority; hence the pair graph has max degree two and no triangle. Mobility excludes degree-one support missing a vertex and a common endpoint. It follows that the only sharp 3x3 incompatible banks are two P4s whose pair sets are complementary after complementing one shore. A 4-word mobile bank must be a C4 and its incompatible opposite bank has at most two words. In particular **one fully mobile bank of at least three words and another bank of at least four words suffice for extension** at four ports: the other bank must have weight two, so among at least four pairs it cannot fix a coordinate and the bound applies.

## Exact five-port proof and entire size frontier

There are twenty possible words of weight two or three. For each of the 2^20 possible subfamilies X, form its *largest* incompatible opposite bank by intersecting the compatibility masks of its words (here compatibility means sharing both a 1 and a 0). If any incompatible Y is fully mobile, the largest bank also is. This proves that no search over smaller opposite banks is needed.

The exact maximum opposing size, for each first bank size, is:

    size X       2  3  4  5  6  7  8  9 10 11 12
    max size Y  12 10  8  7  6  5  4  3  3  2  2

No incompatible fully mobile first bank has any other size. The largest product is 36, and a 6-word example that is its own incompatible bank consists of majority-one on ports {0,1,2} and majority-zero on {2,3,4} (words 3,5,6,7,11,19 in least-significant-bit indexing). This bank is fully mobile and defined by six binary clauses. Thus the upper bound is sharp without and with the majority-closed condition.

Replay (JavaScript, exact integer bitsets):
```js
const p=5,F=(1<<p)-1;
function pop(x){let r=0;while(x){r++;x&=x-1}return r}
const P=Array.from({length:F+1},(_,i)=>i).filter(i=>pop(i)>=2&&pop(i)<=p-2);
const m=P.length,n=1<<m,all=n-1;
const g=P.map(x=>P.reduce((s,y,i)=>s|((x&y)&&(x|y)!==F?1<<i:0),0));
const good=new Uint32Array(n),or=new Uint8Array(n),and=new Uint8Array(n),count=new Uint8Array(n);
good[0]=all;and[0]=F;
for(let s=1;s<n;s++){
 let b=s&-s,i=31-Math.clz32(b),t=s^b;
 good[s]=good[t]&g[i];or[s]=or[t]|P[i];and[s]=and[t]&P[i];count[s]=count[t]+1;
}
const sizes={};for(let s=1;s<n;s++){
 let t=good[s];if(and[s]||or[s]!==F||and[t]||or[t]!==F)continue;
 sizes[count[s]]=Math.max(sizes[count[s]]||0,count[t]);
}
console.log(sizes);
console.log(Math.max(...Object.entries(sizes).map(([a,b])=>Number(a)*b)));
```

## Sharpness in actual frozen graphs

The abstract examples can be realized as projections of frozen K4-free reduced stars. Any binary forbidden assignment (s,t) on distinct ports a,b can be enforced by a fresh internally disjoint path with endpoints a,b. Color the path edges alternately in the two forbidden colors, starting at s and ending at t. Use length three if s=t, length two if s!=t. For the frozen edge-color extension problem, timing through the path forces the next vertex to be the opposite of the preceding forbidden color if the preceding vertex equals it. Hence both endpoints being (s,t) is impossible, and every other endpoint assignment extends by working from an end whose value is not forbidden (or checking the two/three-edge paths directly). Paths for different forbidden pairs have disjoint interiors; the ports are independent. This realizes an arbitrary conjunction of binary clauses without creating a triangle in the reduced link. For these examples no unary clauses are needed.

For p=4 use X={3,6,9}, Y={3,5,10}. In variables a,b,c,d, X enforces a!=c, b!=d, a OR b; Y enforces a!=d, b!=c, a OR b. They are two P4 banks and every cross pair shares a 0 and a 1. For p=5 use the majority bank above at both endpoints. For p>=6 choose disjoint triples A,B, demand majority-one on A and majority-zero on B, leave every other port free, and take X=Y equal to that bank. Each triple permits four words, so size=16*2^(p-6)=2^(p-2). Every coordinate is mobile and every pair shares 1 in A and 0 in B.

To realize the two banks simultaneously, use disjoint auxiliary interiors on the two shores, the same p ports, apexes u,v connected to each other and all ports, and connect each apex only to its own path interiors. Frozen edges consist of the paths. The resulting graph is K4-free: both apex links are triangle-free, and the rest consists of the independently subdivided port-to-port paths. Thus these are actual incompatible frozen instances, not merely Boolean rectangles. They can have degree greater than nine and are not counterexamples to #151 (a different outside coloring may work).

## Interpretation

The unmarked number of feasible words is too coarse. Full one-coordinate mobility lowers the exact product ceiling from 16 to 9 at p=4 and from 64 to 36 at p=5, a factor 9/16 at both seams, but at six ports the unmarked ceiling is restored even with no fixed bits. The p=4 result is useful in the degree-nine four-page reduction: a 3-word fully mobile bank and any 4-word bank must glue; the old product criterion would not see that. This does not establish that all physical nine-site banks meet the hypothesis.

Three older archive mechanisms:
- [Horned-sphere optional-chord budget](https://github.com/eliottcassidy2000/math/commit/5055937d4b8be779b2e6e3b1b0d07e213e20ceef) retains the actual intermediate move family rather than reachability alone; here full mobility still does not retain which coordinates can move together.
- [September Collatz/aliquot carry creation versus caps](https://github.com/eliottcassidy2000/math/commit/5319ac5ed3710bfb441067ef97d1f295195e56ee) separates fresh freedom from retained content; here a port may vary globally while a two-port clause retains a permanent obstruction.
- [March fractional Cayley bit ruler](https://github.com/eliottcassidy2000/math/commit/aac4f81350c7f29a24b682e51911cb4c41b48749) motivates reporting the exact logarithmic change: the four- and five-port threshold improvement is log2(16/9)=0.830... bits, while the six-port improvement is zero. This numerical conversion is not a Shannon-entropy statement about arbitrary distributions.

Next test: extract mobility and majority-relation type from the actual degree-nine four-port chart, especially those with smaller banks. A failed frozen seam alone never disproves the unrestricted graph conjecture.