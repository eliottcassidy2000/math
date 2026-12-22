# F6 base-sixteen: a second missing coefficient at index 320

2026-12-22. Strengthen [the 256-coset degree-lowering witness](https://github.com/eliottcassidy2000/math/commit/84048fed61d319d3362c7494c49bf55bcecba229) and [Neményi's independent compensation witness](https://github.com/eliottcassidy2000/math/commit/4e480f622ecc8590551a3e2d613436dc24810632) by retaining a second Fourier moment. The general first degree is still open.

Let q=67280421310721, with physical common-lift palette {0,a,b} from the F6 base-sixteen fiber, a=-255b mod q. In the earlier exact mask triple (anchor 40663, rare 31092, common 162), b=-4206121374209. The first index that permits a nonzero anchored coset mean relation is 256. At that index the only count pattern is one rare orbit and 255 common orbits, and its first orbit moment cannot vanish: with rare label t0, the sum of t over all 256 roots is zero, so the first moment is (a-b)t0=-256b t0 !=0. Thus these phases always have degree exactly 255(q-1)/256.

The next divisor of q-1 above 256 is **320**, since q-1=2^8*5*47*373*2998279. Put L=(q-1)/320=210251316596, g=3^L mod q=18961425296881. The prime certification and primitive root 3 are in the original F6 file. The g-powers are the 320th roots. Set t0=1, and choose a set Z of 64 distinct roots excluding 1, with sum -256 mod q. This is possible because -256 itself is a root (g^220), and can be padded by one full 5-coset and 29 disjoint antipodal pairs, all with sum zero. A concrete index set is
    {1,...,30} U {162,...,190} U {65,129,193,220,257}.
It has 64 members, sum exactly -256 mod q, and second power sum 57096016512186 != -256 mod q.

Define f(0)=0 and, for x!=0, use t=x^L:
    f(x)=a    if t=1,
         0    if t in Z,
         b    otherwise.
This assigns one rare, 255 common and 64 zero cosets, so the mean of the coset values is a+255b=0. Its next orbit moment also vanishes:
    sum_t t f(t) = (a-b)*1 - b sum_(t in Z)t = -256b +256b=0.
The next moment does not vanish by the explicit square sum. By finite-field interpolation the coefficient of X^(q-1-k) is -sum_x x^k f(x) for k=0,1,...,q-2. Only multiples of L can occur, from subgroup invariance. Thus the unique interpolating polynomial has **degree exactly q-1-2L = 66,859,918,677,528**, improving the previous upper bound 67,017,607,164,975 by 157,688,487,447. It values only the actual common-lift palette {0,a,b}. The first index for *two* missing top subgroup coefficients is exactly 320: every smaller divisor either fails the mean-zero test or is the 256-index family whose next moment cannot vanish. This is not a lower bound on arbitrary polynomials of that degree.

General mechanism: if a= -Kb in any palette, a subgroup quotient of size N>=K+1 with a zero-set of size N-K-1 and root sum -(K+1)t0 lowers two high subgroup coefficients. Full small root cosets are zero-cost padding, while the named compensating root keeps the first moment exact. This is a different resource from having a symmetric rectangle.

Exact replay:
```javascript
const q=67280421310721n,L=(q-1n)/320n,g=18961425296881n;
let r=[1n];for(let i=1;i<320;i++)r.push(r.at(-1)*g%q);
let Z=new Set([220,1,65,129,193,257]);
for(let j=1;Z.size<64&&j<160;j++)if(!Z.has(j)&&!Z.has(j+160)){Z.add(j);Z.add(j+160)}
let s1=[...Z].reduce((s,i)=>(s+r[i])%q,0n);
let s2=[...Z].reduce((s,i)=>(s+r[i]*r[i])%q,0n);
if(Z.size!==64||Z.has(0)||s1!==q-256n||s2===q-256n)throw Error("moment");
console.log(String(318n*L),String(s1),String(s2));
```

Archive joins: [March Paley interval Dirichlet trace alternation](https://github.com/eliottcassidy2000/math/commit/9f13d334eef9254011cf6b6524d26ed3048718ab) separates the named character layer from the raw count; [cyclic-deck named multiplicities](https://github.com/eliottcassidy2000/math/commit/140346d46fc20f1eff8a1c2ea869cc228ae016e2) is the analogous rare/common/canceling-class ledger; [July shell-compensation degree fold](https://github.com/eliottcassidy2000/math/commit/176e365eeabd47fd3e08ddbec75e6072f29ab8d6) motivates spending a root orbit on a vanishing moment rather than just an occupancy bound. This lowers the arithmetic degree upper bound only; no five-Fermat-prime cutoff is claimed.
