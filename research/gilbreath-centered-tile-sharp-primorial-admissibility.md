# The centered four-tile prime boundary cutoff is sharp for full admissibility

**Proved, with a prime-wheel construction and a conditional actual consecutive-prime consequence.** This concerns the restricted centered four-tile bank from [the mixed span/ramp classification](https://github.com/eliottcassidy2000/each-problem/commit/97a22ac606e4fec0779f449fbd692f9287dbfaef) and [the zero-wrap law](https://github.com/eliottcassidy2000/each-problem/commit/3ca7fc44225751b700cdcc0e45c05d5dedbf2793). It is not an unconditional long consecutive-prime construction.

Fix B four-gap tiles, each of total span D=2(a+b), with local adjacent gap difference≤R=b−a and integer normalized digits. Each tile is binary with two 0s and two 1s, or a rising/falling ramp (−1,0,1,2)/(2,1,0,−1). We show that at full **prime-tuple admissibility**, the primorial boundary requirement is optimal in the leading logarithmic constant; even asymptotically maximal ramp density is possible.

## 1. Necessary primorial

The B+1 tile boundaries are precisely 0,D,…,BD relative to the starting prime. If any prime q≤B+1 does not divide D, those offsets occupy all q residue classes. Thus for an admissible prime tuple, necessarily
```
(B+1)# | D.
```
The same holds for a literal prime run if all its marked primes exceed B+1. By the prime number theorem, B≤(1+o(1)) log D. This bound arises from the named boundary progression, not from the binary or ramp frequencies. For actual gaps all ≤G we also have D≤4G.

## 2. A sharp admissible construction with near-maximal ramp density

Choose a primorial P containing every prime ≤B+1 except 5, and some extra primes specified below (never 5). Put
```
a=2P, b=3P, R=P, D=10P.
```
All gaps positive even, a and b opposite nonzero mod 5, and divisible by 3 for B sufficiently large. Use the following three binary words and one ramp:
```
type       interior offset/P       total/P
0101       2,5,7                   10
1010       3,5,8                   10
1100       3,6,8                   10
−1012      1,3,6                   10
```
Choose mod-5 starting coordinate 3 in the wheel where a advances +1. These four tiles are legal and return to that same coordinate. The three binary interior sets have empty intersection. Thus any one forbidden internal offset can be avoided by choosing one of the binary tiles. Between ramps use 1010 (begins 1, ends 0) so the local ceiling is respected at both joins.

For a prime q>B+1, q≤4B+1 and q∤P, scale all offsets by P^{-1} mod q. The forbidden boundary class corresponds to some w with start residue −10w, and to be safe at all boundaries it suffices to choose w∈{B+1,…,q−1}. There are h=q−B−1 candidates. Put
```
O = {1,2,3,5,6,7,8}.
```
For each s∈O the interior offset 10i+s hits the forbidden residue iff i≡w−s/10 mod q. As B<q and q>8, there is at most one tile i in [0,B−1] per s, and different s cannot hit the same tile index. Thus at most seven tiles are affected by this prime.

Process primes q in increasing order. Mark each previously affected tile as unavailable for future primes. For every marked tile, at most seven choices of w for the current prime could hit it. If k primes have previously been processed without promotion, the number of excluded candidates is at most 49k. If a candidate remains, fix it and mark its affected tiles with the unique forbidden internal offset. If not, **promote q into P**; then all offsets vanish mod q and any nonzero start works. Promotion does not invalidate earlier selections: their chosen residues were in units of P, and final P is still invertible at every nonpromoted prime. Choose the actual starting residue only after the construction, by CRT.

At the end every affected tile has at most one forbidden offset over the entire prime bank and can choose one of the three legal binary words avoiding it. Nonaffected even-index tiles are chosen as ramps unless either adjacent tile is affected. All other unaffected tiles are 1010. Affected tiles cannot touch a ramp by construction; remaining ramp joins are legal, and binary-to-binary joins always respect the local ceiling. No neighboring ramps are possible under that ceiling, so one half is the maximal limiting ramp density.

There are at most 7π(4B+1)=O(B/log B) affected tiles. Hence we retain at least ceil(B/2)−3·7π(4B+1) ramps, so their density tends to 1/2. For every processed prime q all boundaries and selected interior points avoid the specified residue. At each included prime q≠5 choose a nonzero starting residue; at 5 use the specified wheel coordinate. At q>4B+1 the 4B+1 offsets cannot cover all residues. This establishes full tuple admissibility, not just a test against 3 and 5.

## 3. Extra primorial width is bounded by an absolute constant

The greedy promotion algorithm in fact needs no promoted primes above B+C for a sufficiently large absolute C. Choose one fixed small-prime wheel W with φ(W)/W≤1/98; such a W exists since the finite Euler products tend to zero. For B exceeding all prime factors of W, any prime in (B+1,q) is coprime to W. Partition the interval of length h=q−B−1 into periods and one remainder. Its number of primes is bounded by
```
h φ(W)/W+φ(W) ≤ h/98+φ(W).
```
So the number of forbidden candidates is at most 49 times this, ≤h/2+49φ(W). Whenever h>98φ(W), a candidate remains. Thus there is an absolute C such that no promotion lies beyond B+C. The constant may be enormous but is independent of B. In particular,
```
D=2(B+1)# · product(promoted primes)
  ≤ 2(B+1)# (B+C)^C
```
for all sufficiently large B. This proves log D=θ(B+1)+O(log B)=(1+o(1))B. Therefore the necessary logarithmic constant is **sharp for full prime admissibility**, simultaneously with asymptotically maximal ramp density. The proof also gives a version with cutoff B+O(B/log B) by the simpler union bound over π(4B+1) primes. No bounded residue test can improve the leading constant for all such admissible tapes.

## 4. Conditional lift to actual consecutive primes

For any one constructed finite tape, let A be its 4B+1 offsets and take the CRT starting classes for all primes up to 4B+1. To force *consecutiveness* as well as primality, for each omitted integer offset d between 0 and BD choose a fresh distinct prime q_d>BD+4B+1, and impose start≡−d mod q_d. These primes are new, and no marked offset collides with d modulo q_d. The progression of starting values thus produced preserves admissibility of the marked linear forms: at each prime dividing its modulus the forms are nonzero, and at other primes multiplication by the modulus is a bijection on residues. **Conditional on Dickson's linear prime-tuple conjecture**, infinitely many starts have all marked numbers prime, while every intervening unmarked integer is composite (for starts larger than the finitely many forcing primes). Thus the same sharp asymptotic logarithmic constant and near-half ramp density would occur in actual consecutive-prime tapes. This is explicitly conditional, not a theorem of prime adjacency or an unconditional Gilbreath bound.

## 5. Exact finite wheel replay

The adaptive implementation does not build the enormous integer P: choosing residues in normalized units is legitimate for each nonpromoted prime. It independently checks the full offset set modulo each such q, the local ceiling, tile sums and the mod-five walk. For B=1000,5000,20000 it constructs admissible tapes with respectively 1,100,568 rising ramps; the finite ramp densities are not the asymptotic half. At B=20000 no additional primes were promoted: log D≈19806.00. For all five replay heights 16,100,1000,5000,20000, 472,126,415 individual prime/offset checks passed (sum of the displayed per-row checks). Some smaller boards have no unaffected ramp; the theorem asserts the asymptotic existence and density, not half at every finite B.

```javascript
function primesTo(n){let a=new Uint8Array(n+1);let p=[];for(let i=2;i<=n;i++)if(!a[i]){p.push(i);if(i*i<=n)for(let j=i*i;j<=n;j+=i)a[j]=1}return p}
function mod(a,p){let r=a%p;return r<0?r+p:r}
function inv10(q){for(let i=1;i<=9;i++)if((i*q+1)%10===0)return (i*q+1)/10;throw Error('bad prime')}
function construction(B){let primes=primesTo(4*B+1),L=B+1,promoted=[];let O=[1,2,3,5,6,7,8],used=new Map,marks=[];for(let q of primes)if(q>L){let inv=inv10(q),shifts=O.map(s=>s*inv%q),found=false;for(let w=B+1;w<q;w++){let touches=shifts.map((s,i)=>[mod(w-s,q),O[i]]).filter(([j])=>j<B);if(touches.some(([j])=>used.has(j)))continue;for(let [j,s] of touches){if(used.has(j))throw Error('duplicate');used.set(j,s)}marks.push([q,w]);found=true;break}if(!found)promoted.push(q)}
let ramps=new Set;for(let i=0;i<B;i+=2)if(!used.has(i-1)&&!used.has(i)&&!used.has(i+1))ramps.add(i);let words=[[0,1,0,1],[1,0,1,0],[1,1,0,0]],tape=[];for(let i=0;i<B;i++){let w=ramps.has(i)?[-1,0,1,2]:words[1];if(used.has(i)){let s=used.get(i);w=words.find(w=>{let x=0;return w.every(j=>{x+=2+j;return x!==s})})}if(!w)throw Error('no word');if(w.reduce((s,x)=>s+x,0)!==2)throw Error('not centered');tape.push(...w)}
for(let i=1;i<tape.length;i++)if(Math.abs(tape[i]-tape[i-1])>1)throw Error('join');let h=3,off=[0];for(let j of tape){h=mod(h+1-2*j,5);if(!h)throw Error('wheel5');off.push(off.at(-1)+2+j)}if(off.at(-1)!==10*B)throw Error('span');for(let [q,w] of marks){if(off.some(x=>mod(x-10*w,q)===0))throw Error('prime wheel q='+q)}let logD=Math.log(10)+primes.filter(q=>(q<=L||promoted.includes(q))&&q!==5).reduce((s,q)=>s+Math.log(q),0);return {B,L,promoted:promoted.length,largestPromoted:promoted.at(-1)??null,extra:marks.length,affected:used.size,ramps:ramps.size,ratio:ramps.size/B,logD,B_over_logD:B/logD,checks:marks.length*(4*B+1)}}

console.log([16,100,1000,5000,20000].map(construction))
```

Archive connections: [centered four-tile midpoint repair](https://github.com/eliottcassidy2000/each-problem/commit/97a22ac606e4fec0779f449fbd692f9287dbfaef), [one-sided wheel wrap](https://github.com/eliottcassidy2000/each-problem/commit/3ca7fc44225751b700cdcc0e45c05d5dedbf2793), and [least-unused-prime primorial multiplier](https://github.com/eliottcassidy2000/each-problem/commit/23e4a3432fb63f9489577ef365c77521c7c5f130). The bridge is the prime-specific named offset assignment, not a statistical sieve independence assumption. The actual unrestricted Gilbreath conjecture remains open.