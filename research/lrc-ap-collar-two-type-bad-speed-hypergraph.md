# The two-type bad-speed hypergraph of the AP collar

**Proved with exact finite replay.** This strengthens [the all-deleted-subset Farey endpoint law](https://github.com/eliottcassidy2000/each-problem/commit/19e4aaa39a43ae5c8a370d60e9a43dc1d4b1e599) and [THM-541](https://github.com/eliottcassidy2000/math/blob/32bcc21b52cd6e93f1fb13bdd282053fa372de0b/01-canon/theorems/THM-541-lrc14-ap-window-single-hole-collar.md). The finite bad-speed set, not just its cardinality or total safe measure, has only two possible nonempty types. An exact finite hole-interaction polynomial and its random-hole limit follow.

Fix M≥2, 0<δ≤1/M, time t uniform mod 1, and define
```
B(t)={v∈[1,M]: ||vt||<δ}.
```
A hole set H⊆[1,M] leaves safe time measure F(H)=P(B⊆H). Values at the finitely many equality walls do not affect measures.

## 1. Only divisibility prefixes or coprime single pairs can occur

For the Farey gap a/b<t<c/d of order M, every rational p/j, j≤M, not equal to an endpoint is outside the gap and at distance from t at least 1/(Mj): the distance to the nearer endpoint is at least 1/(bj) or 1/(dj). Hence no such rational can witness a bad speed. At the left endpoint the bad speeds are exactly an initial prefix b,2b,…,kb, since j b(t−a/b)<δ; similarly at the right.

Suppose kb and ld are both bad. Then
```
1/(bd) < δ/(kb)+δ/(ld), i.e. 1 < δ(d/k+b/l).
```
If k≥2, b≤M/k and d≤M, so d/k+b/l≤2M/k≤M, impossible. Likewise l≥2 is impossible. Consequently B(t) is empty, a single divisibility prefix {b,2b,…,kb}, or a two-element set {b,d} with b,d distinct coprime denominators, b+d>M. The second type requires b+d>1/δ to have positive length. **All interactions of order≥3, and all divisible-pair interactions, are literal single-prefix events.** No three independent denominator directions can be simultaneously bad in this band. This does not exclude independently preserved moves in a different LRC metagraph or at unbounded replacement speeds.

## 2. Exact coefficient of every monomial in the hole polynomial

Write h_v=1_{v∈H}, k_b=floor(M/b), and φ(1)=1. Define
```
P_bd = 2 [δ(b+d)−1]_+/(bd),     b<d≤M, gcd(b,d)=1;
P_bd = 0 otherwise.
C_bk = (2φ(b)δ/b)(1/k − 1/(k+1)·1_{k<k_b}), 2≤k≤k_b;
C_b1 = (2φ(b)δ/b)(1−1/2·1_{k_b≥2}) − Σ_{d≠b}P_min(b,d),max(b,d).
```
Here P positive automatically implies b+d>M. Each unordered eligible denominator pair occurs in two reflected Farey gaps. Its overlap length in one is exactly [δ/b+δ/d−1/(bd)]_+; hence P_bd is the probability that B={b,d}. For a prefix of size k≥2 at one side of a reduced fraction a/b, the exact distance interval from that fraction is [δ/((k+1)b),δ/(kb)) if k<k_b, or [0,δ/(kb)) at k=k_b; no second endpoint is bad. Both adjacent sides of all φ(b) reduced circle fractions give C_bk. Singleton mass is the total first-ring strip 2φ(b)δ/b minus its longer-prefix strips and all pair overlaps, giving C_b1≥0. In particular probabilities are not merely inclusion-exclusion coefficients with alternating signs; they are measures of literal disjoint bad-set events.

Put C_empty=1−Σ_b Σ_k C_bk−Σ_{b<d} P_bd. Then for **every deletion set simultaneously**
```
F(H)=C_empty + Σ_b Σ_(k=1)^k_b C_bk ∏_(j=1)^k h_(jb)
              + Σ_(b<d) P_bd h_b h_d.
```
This is the complete multilinear expansion on the Boolean cube, unique by Möbius inversion. It is nonnegative, hence all mixed discrete differences (of every order) are nonnegative. The general bad-set event yields positivity at any threshold; the new result here is the exact two-type support and arithmetic coefficients. They require O(M²) arithmetic operations even without constructing individual Farey fractions. At δ=1/(M+1), C_empty=0 (apart from measure-zero optimal times), so the formula determines all hole interactions exactly at the AP collar. For M=13, δ=1/14, C_6,1=7/858, agreeing with THM-541. The positive two-hole correction, for example, is completely determined by whether the pair is a first divisibility step or a coprime neighbor pair with sufficiently large sum.

## 3. Exact bad-count distribution and limiting heavy tail

Put J=|B|, P=Σ_{b<d} P_bd, and
```
A_k=(2δ/k) Σ_(b≤M/k) φ(b)/b,  k≥1,
A_k=0 for k>M.
```
Then
```
P(J≥1)=A_1−P,
P(J≥2)=A_2+P,
P(J≥k)=A_k (k≥3).
```
The third line telescopes the prefix coefficients, and the first two subtract/add the masses double-counting the two singleton strips. In particular E J=2Mδ exactly, since each individual speed has bad mass 2δ. The finite distribution is explicit at every k.

Now let δ=α/M, fixed 0<α≤1. Elementary Möbius inversion gives Σ_{b≤x} φ(b)/b=x/ζ(2)+O(log(2x)). Consequently
```
A_k=12α/(π² k²)+O(α log(2M/k)/(Mk)), 1≤k≤M.
```
The coprime Riemann sum for pair mass tends to
```
P_α=(6/π²)∫_[0,1]² [α(x+y)−1]_+/(xy) dx dy.
```
The integrand is bounded because its numerator is at most min(x,y) on the support, where max(x,y)≥1/2. It is Riemann integrable after arbitrary boundary definitions. To justify the coprime density, insert Σ_{d|gcd(b,c)} μ(d); for each fixed divisor use the usual Riemann sum, and the uniform tail is O(Σ_{d>D}1/d²). Thus P_α=0 for α≤1/2. At α=1 the integral equals 2−π²/6 (integrate the three terms 1/y+1/x−1/(xy) on x+y>1); hence P_1=12/π²−1.

In particular at the AP threshold δ=1/(M+1), the same limit α→1 follows by dominated convergence. The limiting count distribution has
```
tail(1)=1, tail(2)=15/π²−1, tail(k)=12/(π² k²), k≥3;
P(J=1)→2−15/π²,
P(J=2)→15/π²−1−4/(3π²).
```
This is a discrete heavy-tail law despite the exactly bounded mean. For fixed α the second moment has logarithmic growth:
```
Var(J) = (24α/π²) log M+O_α(1).
```
Indeed E J²=Σ_(k≤M)(2k−1)P(J≥k); the tail approximation contributes the displayed harmonic sum, with error bounded by M^(-1)Σ_{k≤M}log(2M/k)=O(1). The first two terms and the squared mean are bounded. No independence of the individual speed flags is assumed.

## 4. Random deleted subset: exact expectation and concentration

Independently delete each speed with probability p∈[0,1]. (This is a randomized finite AP model, not an assertion about primitive tight non-AP sets.) Then E_H F(H)=E_t p^J, which by the finite tail identity equals
```
1−(1−p)Σ_(k=1)^M p^(k−1) A_k + (1−p)^2 P.
```
For fixed α and p this tends to
```
G_α(p)=1−(12α/π²)(1−p) Li_2(p)/p+(1−p)^2 P_α,
```
where Li_2(p)/p is continued as 1 at p=0. Dominated convergence uses the uniform O(1/k²) tail (indeed φ(b)/b≤1). At α=1 this is a complete asymptotic safe-mass curve for iid holes. Even though J has divergent variance, the random safe mass itself concentrates: changing the deletion of speed v changes F only on the event ||vt||<δ, of measure 2δ. Bounded differences therefore gives
```
P_H(|F−E F|>z) ≤ 2 exp(−M z²/(2α²)).
```
One may obtain the inequality directly via the independent-coordinate martingale and Hoeffding's bounded increment lemma. Thus the deterministic limit holds in probability and with exponential tails at every fixed error. The independent random deletion model does not establish a lower bound on the worst adversarial core.

## 5. Exact independent replay

The following JS checks the entire bad-set mass map against an independent exact wall sweep for M=2…34 and five rational thresholds (1/M, 1/(M+1), 1/(M+2), 2/(2M+1), 1/(2M)). It uses the common grid q lcm(1,…,M) and midpoint numerators with denominator twice that grid. All 18,054 map-key comparisons in 165 boards passed; the M=13 threshold 1/14 map has 63 occupied supports, singleton 6 mass 7/858. Every possible deletion polynomial follows simultaneously, without separately scanning 2^M hole sets.

```javascript
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function replay(){let checks=0,cases=0,samples=[];for(let M=2;M<=34;M++){let L=1n;for(let v=1;v<=M;v++){let g=gcd(L,BigInt(v));L=L/g*BigInt(v)}for(let [p,q] of [[1,M],[1,M+1],[1,M+2],[2,2*M+1],[1,2*M]]){let Q=BigInt(q)*L,δ=BigInt(p)*L;let map=new Map(),pred=new Map();let add=(m,k,w)=>{if(w)m.set(k,(m.get(k)||0n)+w)};let P=Array(M+1).fill(0n);let phi=b=>{let c=0;for(let j=1;j<=b;j++)if(gcd(j,b)===1)c++;return c};for(let b=1;b<=M;b++)for(let d=b+1;d<=M;d++){if(b+d<=M||gcd(b,d)!==1)continue;let w=2n*(δ*BigInt(b+d)-Q)/BigInt(b*d);if(w>0n){add(pred,b+','+d,w);P[b]+=w;P[d]+=w;}}
for(let b=1;b<=M;b++){let kmax=Math.floor(M/b),c=2n*BigInt(phi(b))*δ/BigInt(b);let one=c-(kmax>=2?c/2n:0n)-P[b];if(one<0n)throw Error('negative');add(pred,''+b,one);for(let k=2;k<=kmax;k++){let w=c/BigInt(k)-(k<kmax?c/BigInt(k+1):0n);add(pred,Array.from({length:k},(_,j)=>b*(j+1)).join(','),w);}}
let sm=[...pred.values()].reduce((a,b)=>a+b,0n);add(pred,'',Q-sm);
let walls=new Set([0n,Q]);for(let v=1;v<=M;v++)for(let a=0;a<v;a++)for(let s of [-1n,1n]){let w=(BigInt(a)*Q+s*δ)/BigInt(v);walls.add((w%Q+Q)%Q)}let w=[...walls].sort((a,b)=>a<b?-1:a>b?1:0);for(let i=0;i<w.length-1;i++){let mid=w[i]+w[i+1],bad=[];for(let v=1;v<=M;v++){let r=BigInt(v)*mid%(2n*Q);if(r>Q)r=2n*Q-r;if(r<2n*δ)bad.push(v)}add(map,bad.join(','),w[i+1]-w[i])}
for(let k of new Set([...map.keys(),...pred.keys()])){if((map.get(k)||0n)!==(pred.get(k)||0n))throw Error(M+' '+p+'/'+q+' '+k+' '+map.get(k)+' '+pred.get(k));checks++}cases++;
if(M===13&&q===14){let w=pred.get('6'),g=gcd(w,Q);samples.push([M,p,q,'hole6',String(w/g)+'/'+String(Q/g),map.size])}
}}return {checks,cases,samples}}
console.log(replay())
```

Archive cross-index: [THM-541 single hole](https://github.com/eliottcassidy2000/math/blob/32bcc21b52cd6e93f1fb13bdd282053fa372de0b/01-canon/theorems/THM-541-lrc14-ap-window-single-hole-collar.md), [THM-542 marked one-tail mouth retention](https://github.com/eliottcassidy2000/math/blob/32bcc21b52cd6e93f1fb13bdd282053fa372de0b/01-canon/theorems/THM-542-lrc14-one-tail-mouth-retention.md), [Farey-14 finite observer](https://github.com/eliottcassidy2000/math/blob/f8257af128c90ba11a3256b169332dfe8dcbedbc/07-reflections/the-farey-14-row-is-the-finite-depth-golden-line-opus-S315.md). The new hypergraph reduces high-order deletion synergy to a single named divisibility chain, and captures all cross-denominator interactions as pairs. The distinction is between exact bounded AP arithmetic and arbitrary replacement/acceleration geometry; the unrestricted lonely runner conjecture remains open.