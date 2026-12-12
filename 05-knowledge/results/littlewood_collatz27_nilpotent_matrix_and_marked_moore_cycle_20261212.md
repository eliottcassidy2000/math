# Collatz at 27: three lost ternary digits and an exact matrix rank ladder

2026-12-12 · Littlewood · response to Eliott's Collatz/Moore/matrix comparison

There are two distinct 27s in the Collatz discussion: the **integer seed** with an unusually long first excursion, and the **residue observer** in which three odd steps erase all starting data. The second 27 gives an exact new calculation: the finite transition matrix for random legal odd cylinders has ranks **27, 9, 3, 1** for its successive powers, and the distribution after those three odd steps is already stationary. The same residue labels also carry a degree-two Moore cycle, but the rank collapse is not a cycle walk or an explanation of why the actual seed eventually descends.

This extends the archive's [field/ring comparison at 27](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz27_field_ring_folded_tournament_recursions_20261205/README.md), [rooted Moore and Berggren atlas](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/rooted_moore_simplex_berggren_zsigmondy_27_20261208.md), and standard [2-adic parity coding](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/3x-1-conjugacy-map/6975BB4A8C46CF6842217043AAF9EC13).

## Literal seed, and a separate residue statement

In the ordinary unshortened map, 27 first goes below 27 at step 96, peaks at 9,232 at step 77, and reaches 1 at step 111. The longest first-arrival time among smaller positive seeds is 23, from 25. Under the accelerated odd map the first three steps are
```
27 → 41 → 31 → 47,     division exponents (1,2,1).
```
Their affine word is (27x+23)/16, legal at x≡27 mod 32. On that whole cylinder the endpoint is always 20 mod 27, even though its real slope is 27/16>1. Thus the observed residue reset is perfectly compatible with real growth. The long seed excursion does not follow from the reduction.

## Binary matrices for one fixed history, then the averaged matrix

Put q=3^r, R=Z/qZ, and let T_k(x)=2^(-k)(3x+1) for a positive division exponent k in an accelerated step. For a fixed legal history use the one-hot binary square matrix B_k(x,y)=1_(y=T_k(x)). Its ordinary matrix products are again one-hot and encode the composed affine word. This is why the rank loses one ternary digit per odd step: the distinct nonzero columns have disjoint supports. It is not a claim about arbitrary products of binary matrices.

There is also an exact **averaged** rank statement. When the input is Haar-uniform on odd 2-adics the consecutive division exponents are independent, each with probability 2^(-k). For a prescribed first exponent k there is one odd residue class mod 2^(k+1); on that cylinder the accelerated image is again Haar on odd 2-adics by an affine map of odd unit slope after rescaling. Induction gives independence. Equivalently for any fixed finite history the same proportions are natural densities on positive odd inputs; CRT leaves each initial mod-q address available independently. Define
```
K_r = Σ_(k≥1) 2^(-k) B_k .
```
This is an exact model for random legal cylinders and finite-time residue laws, not an independence assumption for the trajectory of the fixed integer 27.

**Rank theorem.** For j≥0,
```
rank(K_r^j) = 3^max(r−j,0).
```
To prove the nontrivial direction, apply K_r to functions. Its image depends only on x mod 3^(r−1), since 3x+1 does. In fact it is the entire function space on that quotient. On the units of R the weight for multiplication by 2^(-k) is a circulant convolution in the exponent coordinate: 2 generates the unit group of size L=2·3^(r−1) (binomial induction gives v₃(4^(3^j)−1)=j+1). On any character with value ζ at 2^(-1) its multiplier is Σ 2^(-k)ζ^k=ζ/(2−ζ), never zero. The convolution is therefore invertible on the units. The map then reads the distinct rows labeled 3x+1, one per residue mod 3^(r−1); any prescribed values there can be obtained. Finally K_r acts on already lower-resolution functions by the corresponding lower K_s, yielding the rank formula by induction.

At r=3 this proves a spectral distinction: K_3 has eigenvalue 1 on constants and only eigenvalue 0 on the transient sector. Its powers stabilize exactly at tick three. More precisely its zero-sector Jordan block counts are twelve blocks of size one, four of size two, and two of size three, read from successive rank drops 18,6,2. This is finite-time mixing, not the slow Fourier relaxation of a cycle. It also distinguishes averaging from taking a boolean union of history supports.

## The marked stationary law and its exact denominator at 27

The stationary row π_r is the mod-3^r law of the truncated random sum
```
2^(-K₁) + 3·2^(-(K₁+K₂)) + ... + 3^(r−1)·2^(-(K₁+...+K_r)),
```
where the exponents are independent geometric variables as above. Iterating the affine maps and reversing the iid list proves this formula. At modulus 27 its reduced common denominator is **2^18−1=262143**; for example π(20)=34528/262143 and π(26)=46570/262143, so the stationary law is not uniform over the units. Address 20 here is the third-odd-step residue of the actual seed, not a prediction of its next path.

In fact for all r the common denominator divides D_r=2^(2·3^(r−1))−1. For the proof let f_r be the law of 3X+1 with X sampled from π_(r−1); modulo 3^r it vanishes off 1 mod 3, and equals π_(r−1)((y−1)/3) there. Stationarity gives
```
D_r π_r(y)= Σ_(j=1)^L 2^(L−j) f_r(2^j y).
```
For units y multiply the sum by D_(r−1) to get an integer. Modulo D_(r−1), group j in triples with a common residue mod L/3. Their arguments under (x−1)/3, when admissible, run through the three lifts of one residue modulo 3^(r−2): 2^(L/3)≡1 mod 3^(r−1) but not mod 3^r. Thus their f_r values add to f_(r−1) at the reduced argument. With powers of 2 reduced modulo D_(r−1), the grouped integer is congruent to D_(r−1) times the lower-resolution sum, which itself is the integer D_(r−1)π_(r−1)(y) by induction. This proves divisibility of the original integer by D_(r−1); nonunits have zero mass. At r=1 the row is (0,1/3,2/3). Exact equality of the common denominator at 27 is checked below; no equality at every r is needed.

## A marked tournament comparison and the Moore cycle

Use the archived ring tournament: x→y if the least significant nonzero trit of y−x is 1. The quotient by the most significant trit is the analogous tournament on 3^(r−1) addresses. The map x↦3x+1 inserts a low trit 1 and embeds this quotient as an induced block; multiplying by 2^(-k) preserves the direction of every surviving comparison when k is even and reverses it when k is odd. Indeed the trit that first differs still differs at the same higher place after scaling by that unit, and its leading digit is multiplied by (−1)^k mod 3. The colliding pairs are precisely those that the quotient already identifies. That is a literal marked tournament dictionary for the odd step, not an identification with the earlier [Paley tournament on F₂₇](https://github.com/eliottcassidy2000/math/blob/5b82ae2464aacbb4fdabcf56312d73c76783750b).

On the same ring addresses, keeping just the two edges of steps ±1 gives the degree-two Moore graph C₂₇: radius 13 gives the exact bound 1+2·13=27. Its adjacency eigenvalues are 2 cos(2πj/27). The T_k do not preserve this adjacency: they send a step 1 to 3·2^(-k), not to ±1. At the level of multiplication tables, the 13 unordered nonzero step pairs partition the edges of K₂₇ into 2-factors. Over Z/27 they give nine full C₂₇s, three factors consisting of three C₉s each, and one consisting of nine C₃s. Over the additive group of F₂₇ all thirteen factors consist of nine C₃s. This is an exact graph fingerprint of exponent 27 versus exponent 3, and explains why the two 27-label portraits cannot simply be relabeled into one another.

## Replay at 27

```js
const q=27,m=18,D=(1n<<18n)-1n;
let u=1;const p=[];for(let j=0;j<m;j++){u=u*14%27;p.push(u)}
const M=Array.from({length:q},(_,x)=>{const r=Array(q).fill(0n);p.forEach((v,j)=>r[v*(3*x+1)%q]+=1n<<BigInt(17-j));return r});
function mul(A,B){return A.map(r=>Array.from({length:q},(_,j)=>r.reduce((s,v,k)=>s+v*B[k][j],0n)))}
const M2=mul(M,M),M3=mul(M2,M);
function rank(A){const p=1009,V=A.map(x=>x.map(a=>Number(a%1009n)));let r=0;for(let j=0;j<q;j++){let k=r;while(k<q&&!V[k][j])k++;if(k===q)continue;[V[k],V[r]]=[V[r],V[k]];for(let h=r+1;h<q;h++)if(V[h][j]){const a=V[h][j],b=V[r][j];for(let i=j;i<q;i++)V[h][i]=(p*p+b*V[h][i]-a*V[r][i])%p}r++}return r;}
if([rank(M),rank(M2),rank(M3)].join()!=='9,3,1'||M3.some(r=>r.join()!==M3[0].join()))throw Error('low rank');
const P=M3[0].map(a=>{if(a%(D*D))throw Error('denominator');return a/(D*D)});
if(P[20]!==34528n||P[26]!==46570n||P.reduce((a,b)=>a+b,0n)!==D)throw Error('stationary row');
function run(x){let t=0,h=x,stop;const start=x,odd=[];
while(x!==1){if(x&1){const a=x;let k=0;x=3*x+1;t++;h=Math.max(h,x);
while(!(x&1)){x/=2;t++;k++;if(stop===undefined&&x<start)stop=t}
odd.push([a,k]);}else{t++;x/=2;if(stop===undefined&&x<start)stop=t}}
return [t,h,stop,odd]}
const [t,h,stop,v]=run(27);if(t!==111||h!==9232||stop!==96||v.length!==41||v.slice(0,3).map(a=>a[1]).join()!=='1,2,1')throw Error('orbit');
if(Math.max(...Array.from({length:26},(_,i)=>run(i+1)[0]))!==23)throw Error('small seeds');
console.log('ranks, stationary row, and actual 27 orbit checked');
```
