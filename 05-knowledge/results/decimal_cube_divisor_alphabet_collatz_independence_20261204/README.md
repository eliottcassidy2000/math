# Nine digit-cubing attractors, the divisor alphabet, and independent Collatz clocks

Let C(n) be the sum of the cubes of decimal digits, and let T be the Collatz shortcut. This identifies the original provenance of the two triples left open in the [six-branch Collatz note](../collatz_report_run_six_branch_fan_20261204/README.md): they are literally the two period-three orbits of C. See the historical digit-function work [Sums of Functions of Digits](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/sums-of-functions-of-digits/AFC1B5E10EDE7DC4E764C098BA3064BC) and the [published decimal problem](https://cms.math.ca/wp-content/uploads/crux-pdfs/Crux_v7n03_Mar.pdf#page=28). The classification is classical; the quotient and independence results below are separate.

## 1. Nine positive attractors, not nine periodic integers

The exact positive cycle list is
```
(1), (153), (370), (371), (407)
(136,244), (919,1459)
(55,250,133), (160,217,352)
```
There are nine attractors and fifteen positive periodic points, plus 0 as a separate fixed point. Numbers with at least five digits satisfy C(n)≤729 times the digit count, strictly smaller than n. On 2000–2195 the first two digits are 20 or 21 and C(n)≤1467; on 2196–2999 the bound 2195 suffices; 3000–9999 have C(n)≤2916. Thus every orbit enters [0,2188] and the interval is closed. It is the smallest closed initial interval containing the positive cycles: the presence of 1459 requires including 999, whose image is 2187; then 1999 forces 2188. Exhaustion of these 2189 states gives the table, and every positive multiple of 3 reaches 153. Maximum distance to a cycle in this interval is 13 (one witness is 177). Over 1 through 2188, the basin counts in the displayed order of representatives 1,153,370,371,407,136,919,55,160 are 39,729,372,649,80,22,72,123,102. These are finite counts, not asymptotic basin densities.

The 16 periodic points including zero can be named by four bits, but their dynamics cannot be an affine permutation of a binary four-space: there are six fixed points, whereas a nonempty affine fixed-point locus has power-of-two size. This separates the size coincidence from the earlier Fano/Bott structure. For Collatz, the same six labels report exact actual mergers, not these two directed three-cycles. E.g. the decimal cycle sends 55→250; the shortcut sends 55→83→125 and 250→125.

## 2. The exact ten-letter bridge to p²qr

The [proper-divisor balance classification](../arithmetic_braids_20260917_divisors.md) has shapes p, p³, p²qr. For p²qr the ten letters consist of seven squarefree divisors and three others, with a built-in labelled bijection of those three with the prime set. The [divisor-word model](../duck_primes_20260925.md) rotates the prime labels: a single fixed pqr, then three three-cycles on the singleton subsets, the two-element subsets, and the nonsquarefree copy.

There is a literal decimal transport of this action, not a multiplicative substitution of primes:
```
pqr                 ↔ 0
prime singleton set ↔ (1,4,7)
two-prime products  ↔ (3,6,9)
nonsquarefree copy  ↔ (2,5,8)
```
The classes of digit cubes modulo 9 are exactly 0 on {0,3,6,9}, +1 on {1,4,7}, and −1 on {2,5,8}. Thus the transported global rotation preserves C(n) mod 9. It has the same orbit type 1+3+3+3, and deleting the seven squarefree **constant words** gives exactly (10^k−7)/3 orbits on k-digit words with leading zeros allowed, as in the earlier divisor calculation. This does not make the old divisibility graph into a decimal graph, or replace actual cubing by this permutation. It is a colour rotation preserving the modular report.

For an exact audit of what the modular report loses, order the three moving triples by lowest digit. For each digit the two changes (C(σword)−C(word), C(σ²word)−C(word)), divided by 9, are
```
(1,4,7): (7,38), (31,-7), (-38,-31)
(2,5,8): (13,56), (43,-13), (-56,-43)
(3,6,9): (21,78), (57,-21), (-78,-57).
```
Each individual triple has exact equal sums under all three global rotations only if its three histogram counts agree. Across triples, the difference vectors can cancel. The shortest unbalanced histogram with all three exact cube reports equal has 16 digits, e.g. 4475555888883333 with common sum 3639. The replay certifies minimality: remove any common multiplicity of the three digits in a fiber (its three vectors sum to zero), then enumerate the remaining three histograms each having minimum coordinate zero. Each fiber is rank two so each output difference pair uniquely identifies such a normalized histogram. The first two fibers determine the required third via a lookup. Exactly three minimum histograms are the rotations of the displayed example. This is an exact “same report from distinct states” example, not a new fixed point.

## 3. Three quadrangles, three different jobs for the moduli

The [arithmetic Fano quadrangles](../three_arithmetic_fano_quadrangles_20261204/README.md) use P={2,3,5,7}, U={1,3,7,9}, Q={4,5,3,9}; their common three membership bits give the seven nonzero binary addresses. That incidence remains useful, but is not transported by numeric cubing. Here are the actual maps:

* Mod 3, cube is identity and so is C on residues, because the base 10 is 1 mod3.
* Mod 10, cubing on U is inversion: 1 and 9 fixed, 3 and 7 exchanged. In particular the first-prime set P is not a unit set mod10 (2 and 5 are nonunits). This is an individual last-digit power rule, not a quotient of C.
* Mod 4, cubing fixes odd residues and sends even residues to zero. Mod 11, Q is the nonidentity part of a fifth-root subgroup; cubing is the inverse four-step clock to squaring, i.e. 4→9→3→5→4. CRT can combine this clock with a fixed odd phase mod4 when cubing an integer. For a digit-sum operation the mod11 report is instead the additive sum of individually cubed digits, while the input residue uses alternating signs. One does not follow from the other.
* Modulo 9 the relevant operation is the three-way cube class (0,+1,−1); it preserves the global digit-colour rotation above. It is not a quotient by the input residue mod9: 2 and 11 are congruent mod9 but their digit-cube totals are 8 and 2.

**Complete modular quotient theorem.** C(n) mod m depends only on n mod m iff m divides 3. Proof: if there is a quotient f, it is onto since a word of q ones has cube total q for every nonnegative q. Appending zeros leaves C unchanged, so f is invariant under multiplication by 10. Repeated multiplication kills the 2- and 5-parts of input residues; surjectivity forces m coprime to 10. Now concatenate two nonoverlapping decimal blocks, with the left shifted by an arbitrarily large exponent divisible by the order of 10 mod m. The input residues add and so do the cube totals, even when the two original inputs would have carried if added directly. Hence f is additive. As f(1)=1 it is the identity. Testing digit 2 gives m|6, hence m|3. The converse is the first bullet.

## 4. An exact independence theorem for arbitrary input clocks

The lack of a quotient has a constructive converse stronger than a few counterexamples. Fix any m and input residue v mod m. Every sufficiently large output Q with
```
Q ≡ v mod gcd(m,3)
```
is the exact digit-cube sum of arbitrarily large positive integers n≡v mod m. The congruence is necessary by the mod3 identity.

Proof. Write m=m₀ m₁ with m₀ supported on 2 and 5 and m₁ coprime to 10. Fix a decimal suffix r of length k with m₀|10^k and r≡v mod m₀. Above that suffix use digits 1 and 2 at distinct positions, all large multiples of the order of 10 modulo m₁ (any positions if m₁=1). Write B for the number of ones and C₂ for the number of twos. These add B+2C₂ to the input residue mod m₁ but B+8C₂ to the cube total. Thus solve
```
6 C₂ ≡ Q − C(r) − v + r (mod m₁),
B = Q − C(r) − 8 C₂.
```
The solvability condition is exactly the indicated mod3 condition; the least nonnegative C₂ is bounded independently of Q, so B is nonnegative for all sufficiently large Q. Place the digits, and slide the leading positions to obtain arbitrarily large starts without changing either report. In particular one can prescribe both mod4 and mod11 phases, or all decimal suffixes represented by a fixed modulus, without constraining the output beyond the sole shared mod3 residue.

For a chosen basin take Q to be an arbitrarily large multiple by a power of 10 of its representative (appending zeros preserves the next cube total). A [finite Collatz parity word](https://web.williams.edu/Mathematics/sjmiller/public_html/372Fa15/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf) specifies a class mod a power of two, so **every finite Collatz word occurs with each of the nine positive cube basins**. More strongly the [all-fail square-norm prefix construction](../square_norm_collatz_phase_separation_20261204/README.md) uses only that dyadic modulus and primes greater than 3. Its refined address is still coprime to 3. Hence one can simultaneously choose any finite Collatz word, have every repair tested along that word fail, and independently choose any one of the nine cube attractors.

This gives a sharp Report-and-Run distinction. Digit-cubing can report a small complete kernel because a uniform digit-length contraction is proved. Collatz can share a tail after an actual meeting and can realize every finite address word, but that does not give any comparable globally trapping interval. The arithmetic overlap of cycles or local modular clocks does not supply such a bound.

## Replay

```js

const f=n=>[...String(n)].reduce((s,d)=>s+Number(d)**3,0);
const D=2188, s=new Map();
for(let n=0;n<=D;n++){let a=[n],xs=new Map([[n,0]]);let y=f(n);
 while(!xs.has(y)){xs.set(y,a.length);a.push(y);y=f(y);}
 const k=xs.get(y),c=a.slice(k),j=c.indexOf(Math.min(...c)),z=[...c.slice(j),...c.slice(0,j)],key=z.join(",");
 if(!s.has(key))s.set(key,{cycle:z,n:0,depth:-1,slow:0});let e=s.get(key);e.n++;if(k>e.depth)e.depth=k,e.slow=n;}
const cyc=[...s.values()].sort((a,b)=>a.cycle[0]-b.cycle[0]);
const P=[0,4,2,5,1,9,7,3];const rev=new Map(P.slice(1).map((x,i)=>[x,i+1]));
const map=[0,4,5,6,7,8,9,1,2,3], vec=Array.from({length:10},(_,i)=>[map[i]**3-i**3,map[map[i]]**3-i**3]);
let hit=null, counts=[];
for(let lim=1;lim<=12&&!hit;lim++){let sols=[];
function go(a,x,y,g){if(a.length===lim){if(!x&&!y&&new Set(a.map((v,i)=>v===map[v])).size>=0){
 let cnt=Array(10).fill(0);a.forEach(v=>cnt[v]++);if(cnt.some((n,i)=>n!==cnt[map[i]]))sols.push(a);}
return;}
for(let j=g;j<=9;j++)go([...a,j],x+vec[j][0],y+vec[j][1],j);}
go([],0,0,0);if(sols.length)hit={lim,sols:sols.slice(0,12),count:sols.length};}
console.log({cyc,maxDepth:Math.max(...cyc.map(e=>e.depth)),hit});

```

```js

const D=Array.from({length:3},(_,i)=>[i+1,i+4,i+7]);
const bet=D.map(C=>C.map((x,i)=>[(C[(i+1)%3]**3-x**3)/9,(C[(i+2)%3]**3-x**3)/9]));
const F=bet.map(V=>{let E=[];for(let a=0;a<=35;a++)for(let b=0;b+a<=35;b++)for(let c=0;a+b+c<=35;c++)if(Math.min(a,b,c)===0)E.push({n:a+b+c,x:a*V[0][0]+b*V[1][0]+c*V[2][0],y:a*V[0][1]+b*V[1][1]+c*V[2][1],v:[a,b,c]});return E;});
const cache=new Map(F[2].map(a=>[`${a.x},${a.y}`,a]));let best=36,hit=[];
for(let a of F[0])for(let b of F[1]){if(a.n+b.n>best)continue;let c=cache.get(`${-a.x-b.x},${-a.y-b.y}`);if(!c||a.n+b.n+c.n>best||a.n+b.n+c.n===0)continue;let n=a.n+b.n+c.n;if(n<best)best=n,hit=[];hit.push([a.v,b.v,c.v]);}
const word=hit[0]?.map((v,i)=>v.map((n,j)=>String(D[i][j]).repeat(n)).join("")).join("");
console.log({bet,count:hit.length,best,word,hit:hit.slice(0,10),total:word&&[...word].reduce((s,d)=>s+Number(d)**3,0)})

```
