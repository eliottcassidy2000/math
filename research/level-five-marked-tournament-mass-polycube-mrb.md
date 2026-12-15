# Level-five tournament mass and a polycube realization of the MRB factorial

This combines the [old five-site MRB and tournament note](https://github.com/eliottcassidy2000/math/blob/66502235a02069f2743e43ae58dedf8a6766bf0f/05-knowledge/results/golden_prime_seams_20261203/FIVE.md) with the [level-five cover](https://github.com/eliottcassidy2000/math/blob/65fae48fcd2c6fc4230b8008c537526080de187c/research/level-five-sixty-golden-norm-fermat-and-rational-moore.md) and both linked sources. There are two exact connections, not a common cause for every maximum at five.

## Put the five-vertex tournaments on the level-five modular cover

Identify PSL₂(F₅)≅A₅ with the alternating relabelings of five letters. Let X be the 1,024 labeled tournaments and let Y(5) be the level-five modular sphere with its 12 cusps removed, carrying the A₅ deck action. The associated finite orbifold cover of Y(1) is (Y(5)×X)/A₅. Its components are exactly the A₅-orbits of X, with component Y(5)/H for stabilizer H. Every tournament automorphism has odd order: an involution would swap some pair and reverse its directed edge. In particular every S₅-orbit splits into two A₅-orbits. At order five an anti-involution has cycle type 2²1, hence is even; all anti-automorphisms differ by automorphisms and have the same parity. Thus converse fixes both A₅-components above a self-converse class and pairs sheets above distinct converse classes.

The exact five-site census, checked below, splits by stabilizer order:
| Stabilizer order | Self-converse S₅-classes | Distinct converse pairs |
|---:|---:|---:|
|1|5|1|
|3|2|1|
|5|1|0|

This refines the unweighted ratio 8/2=4 (the earlier global maximum applies only where there is a distinct converse pair). Each component has orbifold mass −χ(Y(5)/H)=10/|H|. Its fixed-side mass is 2(5·10+2·10/3+2)=352/3. Counting each distinct converse pair of A₅-components once, the other side has mass 2(10+10/3)=80/3. Hence **the modularly weighted ratio is 22/5, not 4**. Their full mass is 352/3+2·80/3=512/3, equally 1,024 times the base mass 1/6. In stack conventions the base mass is 1/12 and the total is halved; the ratio is unchanged. The cover components, not labeled points, are what converse fixes. The fixed-point-free reversal of an actual labeled tournament is not contradicted.

## Kurz's extremal arms give the factorial as a top coefficient

In dimension d, take one unit cell at the origin and h added cells on each positive coordinate axis, h a nonnegative integer. The convex hull is [0,1]^d plus h times the standard coordinate simplex. This is a balanced arm model in [Kurz's polycube extremal result](https://arxiv.org/abs/2612.18485) (see also [the original article](https://arxiv.org/abs/math/0702786)). Partition the hull according to which coordinates exceed 1. For any chosen k such coordinates, the positive excesses form a simplex of volume h^k/k!, while the other coordinates contribute unit volume. Thus the full hull volume is
```
V_d(h) = Σ_(k=0)^d binom(d,k) h^k/k! .
```
This is L_d(−h), a Laguerre polynomial. Set d=n−2 and multiply by the Gaussian mass π^(n/2). The top h-coefficient is exactly a_n=π^(n/2)/(n−2)!. The factorial therefore has a literal simplex-volume meaning in the linked geometry. Its unique peak as a function of n is still 3, because a_(n+1)/a_n=√π/(n−1); the dimension-five maximum of Euclidean unit-ball volume uses a different denominator, Γ(n/2+1).

There is even a finite-arm approximation to the MRB input. The old a_n cross-ratio equals n. Replace a_n by π^(n/2)V_(n−2)(h)/h^(n−2) and the cross-ratio becomes
```
R_n(h) = (1+h) V_(n−1)(h)/V_n(h) → n .
```
Coefficient comparison gives 1≤R_n(h)≤min(n,1+h) for all n≥1. At n=1 the ratio is 1. Put Φ_n=n!V_n(h)/h^n. The lower-degree correction is Φ_n=Σ_(j=0)^n (n)_j²/(j!h^j), with falling factorials. Since 0≤Φ_n−Φ_(n−1)≤(2n/h)e^(n²/h) (differentiate the squared falling factorial between n−1 and n), for n≤√h one has |log(R_n(h)/n)|≤O(n/h). Hence the first N finite-arm MRB summands (−1)^n(R_n(h)^(1/n)−1), compared to the actual first N terms, have total absolute error O(N/h) for N≤√h. Choosing N=⌊√h⌋ and adding the ordinary alternating tail gives an explicit O(log(h)/√h) approximation by finite convex hulls. The MRB value is not ζ(−1).

## The Lean source says precisely where to stop the finite analogy

The [linked Lean theorem, lines 27–40](https://github.com/cameronfreer/vc-simpler/blob/main/VCSimpler/FO/DecidableFirstOrderCounterexample.lean#L27-L40) asserts a complete theory with decidable consequences and a decidable universal–existential axiomatization, with countably many finite-arity complete types, whose countable models cannot form any nonempty perfect family of pairwise nonisomorphic graphs. It also supplies ℵ₁ isomorphism types. This is an instructive contrast: the finite five-site orbit quotient is explicitly canonicalizable, whereas decidable consequence and a small fragment do not provide perfect isomorphism separation for the linked infinite model family. That separation claim, not a claim about halting of a particular canonical-labeling program, is what is formalized there.

## Five-site replay

```js
console.log((()=>{

const n=5, es=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)es.push([i,j]);
const M=(1<<es.length)-1, ix=new Map(es.map(([i,j],a)=>[i*10+j,a]));
const perms=[];function rec(v){if(v.length===n){let odd=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)odd^=+(v[i]>v[j]);perms.push([v,odd]);return;}
for(let i=0;i<n;i++)if(!v.includes(i))rec([...v,i]);}rec([]);
const sets={}; const seen=new Set;
function rel(m,p){let v=0;es.forEach(([i,j],a)=>{let x=p[i],y=p[j];const k=ix.get(Math.min(x,y)*10+Math.max(x,y));if(((m>>a)&1)^+(x>y))v|=1<<k;});return v;}
for(let m=0;m<=M;m++)if(!seen.has(m)){
 let a=0,oddAut=0,s=0,oddAnti=0;
 for(const [p,odd] of perms){const v=rel(m,p);seen.add(v);if(v===m){a++;oddAut+=odd;}if(v===(m^M)){s++;oddAnti+=odd;}}
 const key=a+":"+(s?1:0)+":"+oddAut+":"+oddAnti;sets[key]=(sets[key]??0)+1;
}return sets;
})());
```
