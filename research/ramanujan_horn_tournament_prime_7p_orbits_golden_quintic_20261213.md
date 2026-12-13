# Horn transport in the prime and seven-times-prime Hamilton strata

Let H(T) be the number of directed Hamilton paths counted as ordered vertex words in a finite tournament T. Let the fundamental group of Alexander's horned exterior act on the vertex names through a finite permutation group, and count the number of *distinct labelled boards* in the orbit of T. The action need not preserve T individually. We count only non-singleton orbits.

**Result.** The unrestricted minimum is [Lagrange's eight states](https://github.com/eliottcassidy2000/math/blob/b7d86340f97f7462c21e2c2be9e7bdf8f086bb72/research/horned_exterior_minimal_tournament_state_orbit_20261213.md). In the prime stratum H=p, the minimum is **20**, attained at p=3. In the stratum H=7p, the minimum is **24**, attained at p=593. These are uniform minima over the indicated strata, not the minimum for every p. In particular the eight-state transport cannot carry the proposed prime-to-seven-times-prime construction at either end. Non-equivariant constructions are not ruled out.

## 1. Proof of the orbit bounds

By [Alexander's construction](https://doi.org/10.1073/pnas.10.1.8) and the free-group direct system in [Hatcher, Example 2B.2](https://pi.math.cornell.edu/~hatcher/AT/AT.pdf#page=179), the exterior group is perfect: each generator becomes a commutator of two child generators. Thus any finite image P on labels is perfect. A board stabilizer J consists of automorphisms of its tournament and has odd order: a nonidentity involution swaps the endpoints of an arc. Its action on complete ordered paths is free, so |J| divides H(T).

Pass to the faithful transitive image Q on the m boards. Its point-stabilizer order d divides |J|, hence divides H(T). A nontrivial Q has even order by the odd-order theorem. If its order were 2 mod 4, left multiplication by an involution in the regular action would have odd sign, contradicting perfectness. Thus 4 divides |Q| = md. Since d is odd, 4 divides m. Size four is impossible because S₄ is solvable.

For (m<24) the only possibilities are 8,12,16,20. Since Q ≤ Sₘ, any prime factor of d is at most m. If p>m then d divides 7 and there is no nonabelian simple composition factor of Q. Otherwise |Q| ≤ 20 × 7 × 19 = 2660. A nontrivial perfect group has a nonabelian simple composition factor. The [small-order table of the GAP Character Table Library](https://www.math.rwth-aachen.de/homes/Thomas.Breuer/ctbllib/ctbltoc/views/simplebyorder.html), or the order formulas of the finite simple groups, gives the factor-order possibilities (60,168,360,504,660,1092,2448,2520). Testing their divisibility into md, where d divides p or 7p, leaves only:

| Board orbit m | Prime p | Stabilizer order d |
|---:|---:|---:|
| 8 | 3 | 21 |
| 12 | 5 | 5 or 35 |
| 16 | 3 | 21 |
| 20 | 3 | 3 or 21 |

For H=p, size 12 would require an automorphism of order 5 of a tournament with only five paths. Its five-cycle on vertices induces a circulant tournament with 15 paths: normalize one winning difference to 1 and use the remaining possibilities ({1,2}) and ({1,-2}), equivalent by multiplication by 3. The 15-path count is checked below. Paths of an induced subtournament inject into the full path set by greedy insertion of the other vertices in a fixed order. Therefore the lower bound is 20. For equality take a directed triangle followed by two singleton SCCs in transitive order. It has exactly three paths, with stabilizer C₃ in A₅, so its orbit has 60/3=20 states.

For H=7p, the candidate values in the table are only 21 and 35. The [archived all-order omission theorem](https://github.com/eliottcassidy2000/math/blob/d3029a28b767d0f0f60575e1d0b1597966b8e977/01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) rules out 21. [Session 196's first symmetric (7p) stratum](https://github.com/eliottcassidy2000/math/blob/d3029a28b767d0f0f60575e1d0b1597966b8e977/session196/orbit-spectrum/PROOF.md) rules out a nontrivial automorphism at 35, because 5<593. (Both inputs concern Hamilton **paths**, not cycles.) For equality use Session 196's 10-vertex witness with seven-vertex carousel and three fixed outside labels. The witness has 4151 = 7 × 593 paths and automorphism order seven. Acting on the carousel names by the seven-nonzero-vector action of GL₃(2) leaves exactly the carousel translations in the stabilizer. Thus m = 168/7 = 24. Both A₅ and GL₃(2) actually occur as horned-exterior images using the commutator replays in [Gauss's note](https://github.com/eliottcassidy2000/math/blob/3b4730b9046ff6746c90d8ed4dc7ccb07a662b9f/research/gauss_alexander_horned_tournament_spectrum_transport_20261213.md) and the cited eight-state result. The latter's Paley board has 189 = 21 × 9 paths, in contrast to the carousel's 175. Chan–Pak's [odd spectrum conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) is not proved by these restrictions.

## 2. The golden quintic has a fixed pentagon pair; the horn's A₅ cannot

This is the precise four-to-five threshold on *labels*, not a threshold for embedding a wild sphere. The exterior has no nontrivial transport on four labels because S₄ is solvable. On five labels the nontrivial perfect image is A₅. For the Galois comparison, any irreducible characteristic-zero quintic is solvable by radicals exactly when its root group fixes one of the **six unordered pairs of complementary undirected pentagons** in K₅. This finite test is a permutation form of the classical sextic resolvent, not a new formula for solving quintics.

Indeed the six pairs correspond bijectively to the six Sylow-5 subgroups of S₅: the four nonidentity powers of a five-cycle give two unoriented pentagons, interchanged by passing to diagonals. A stabilizer is exactly the normalizer C₅ ⋊ C₄ of its rotation group, which is solvable. Conversely a solvable transitive group of prime degree five has a minimal nontrivial normal subgroup which is elementary abelian and transitive (equal orbit sizes divide five). A faithful transitive abelian action is regular, so this subgroup is a C₅. Its normalizer fixes the pentagon pair.

In the [December 3 solvable golden trace quintic](https://github.com/eliottcassidy2000/math/blob/d3029a28b767d0f0f60575e1d0b1597966b8e977/05-knowledge/results/golden_quintic_recursive_colors_20261203/QUINTIC.md), `D₅(X) − 3 = X⁵ − 5X³ + 5X − 3` has root group C₅ ⋊ C₄, so that group fixes its pair. It moves a regular oriented tournament through four states. For the A₅ horn quotient, or for the [October 19 nonsolvable source-flow quintic](https://github.com/eliottcassidy2000/math/blob/d3029a28b767d0f0f60575e1d0b1597966b8e977/05-knowledge/results/planar_quintic_s5_petersen_resolvent_20261019.md) after adjoining its own discriminant square root, the six pairs form one orbit (stabilizer D₁₀), and the oriented board has 12 states (stabilizer C₅). Equal local board counts cannot distinguish these actions.

There is also a literal golden character here. In A₅ the powers (g,g^{-1}) of a five-cycle are conjugate, and (g^2,g^{-2}) form the other class. In [Klein's icosahedral rotation representation](https://archive.org/details/vorlesungenber00kleiuoft) their traces are respectively (1+2cos(2π/5)=φ) and (1+2cos(4π/5)=1-φ), naming (g) by the smaller positive rotation. The odd affine multiplier (2) conjugates the first class into the second. The same nonsquare multiplier on the golden quintic conjugates √5, swapping those two numbers. Thus the golden quadratic read sees the difference between the two fivefold rotations, **not** whether the whole quintic group is solvable.

## 3. A local constraint on the older coefficient problem

The [polarized golden quarter-turn](https://github.com/eliottcassidy2000/math/blob/d3029a28b767d0f0f60575e1d0b1597966b8e977/05-knowledge/results/golden_quintic_polarized_pentagon_20261209/README.md) is an honest rank-two transport of the solvable multiplier phases. It cannot be extended at rank two to detect the horn's A₅ action in characteristic zero. A nontrivial representation of simple A₅ would be faithful, has determinant 1 by perfectness, and in dimension two all nonidentity involutions would have to map to the same (-I). The minimal rank over ℚ(√5) is three: the icosahedral representation is defined over that field by using the usual vertex coordinates ((0,±1,±φ)) and their cyclic permutations. Over ℚ the minimum is four, since an order-five element requires the degree-four cyclotomic factor, and the augmentation representation of the five roots attains it. This is a constraint on a proposed **linear carrier**, not a global absolute shtuka or a consequence about its integral carry at 5.

## Exact replay (JavaScript)

```js
const p=x=>x.length?x.flatMap((a,i)=>p(x.filter((_,j)=>i!==j)).map(y=>[a,...y])):[[]], labels=n=>Array.from({length:n},(_,i)=>i), ps=p(labels(5)), pm=(a,b)=>b.map(x=>a[x]), key=a=>a.join(''), even=a=>a.reduce((v,x,i)=>v+a.slice(i+1).filter(y=>y<x).length,0)%2===0;
const t=[1,2,3,4,0], neg=[0,4,3,2,1], tw=[0,2,4,1,3], inv=a=>a.map((_,i)=>a.indexOf(i)), cp=(a,b)=>pm(pm(a,b),inv(a));
const pp=[t];for(let j=1;j<4;j++)pp.push(pm(t,pp[j-1]));
const C=ps.map(g=>[...pp.map(x=>key(cp(g,x)))].sort().join('|'));
const A=ps.filter(even), F=ps.filter((g,i)=>C[i]===C[0]);
const orb=(G,f)=>new Set(G.map(f)).size;
const cm=(g,k)=>+([1,2].includes((g[k[1]]-g[k[0]]+5)%5));
const pairs=labels(5).flatMap(i=>labels(5).filter(j=>j>i).map(j=>[i,j]));
const b=g=>pairs.map(k=>cm(g,k)).join(''), c=(g,i)=>key(cp(g,pp[i]));
const check=(x)=>{if(!x)throw Error('replay')};
check(new Set(C).size===6 && F.length===20 && A.filter(g=>F.includes(g)).length===10 && orb(A,b)===12 && orb(F,b)===4 && even(neg)&&!even(tw)&& cp(tw,t).join('')===key(pp[1]));
check(orb(A,g=>c(g,0))===12 && orb(A,g=>c(g,1))===12&&!A.some(g=>c(g,0)===key(pp[1])));
function H(R){const n=R.length,V=(1<<n)-1,d=Array.from({length:V+1},()=>new Uint32Array(n));for(let i=0;i<n;i++)d[1<<i][i]=1;for(let s=1;s<=V;s++)for(let i=0;i<n;i++)if(d[s][i])for(let j=0;j<n;j++)if(!(s&(1<<j))&&(R[i]&(1<<j)))d[s|(1<<j)][j]+=d[s][i];return d[V].reduce((x,y)=>x+y,0)}
const rows=D=>labels(7).map(i=>D.reduce((x,d)=>x|(1<<((i+d)%7)),0));
const counts=[H(rows([1,2,4])),H(rows([1,2,3])),H([142,156,184,240,225,195,135,512,255,383])];check(counts[2]===4151);
function mul(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&8)a^=11;}return c;}
const pow=[1];for(let i=1;i<7;i++)pow.push(mul(pow[i-1],2));
const G=[];for(let a=1;a<8;a++)for(let b=1;b<8;b++)for(let c=1;c<8;c++){const r=pow.map(x=>pow.indexOf(((x&1)?a:0)^((x&2)?b:0)^((x&4)?c:0)));if(new Set(r).size===7&&r.every(i=>i>=0))G.push(r)}
const tape=(R,g)=>{const gi=inv(g);return labels(R.length).flatMap(i=>labels(R.length).filter(j=>j>i).map(j=>+(Boolean(R[gi[i]]&(1<<gi[j]))))).join('')};const R=[142,156,184,240,225,195,135,512,255,383];
const o=[orb(G,g=>tape(rows([1,2,4]),g)),orb(G,g=>tape(R,[...g,7,8,9]))];
check(o[0]===8&&o[1]===24);
console.log({pentagonPacks:new Set(C).size, goldenStates:orb(F,b),alternatingStates:orb(A,b),counts,orbits:o});
const S=[60,168,360,504,660,1092,2448,2520], out=new Set();
for(const n of [8,12,16,20])for(const q of [3,5,7,11,13,17,19,23]){
  for(const d of new Set([1,7,...(q<=n?[q,7*q]:[])])){
    if(S.some(k=>(n*d)%k===0))out.add([n,q,d].join(','));
  }
}
check([...out].sort().join(' ')==='12,5,35 12,5,5 16,3,21 20,3,21 20,3,3 8,3,21');
const primeRows=[26,28,25,16,0];
check(H(primeRows)===3&&orb(A,g=>tape(primeRows,g))===20);
check(H(labels(5).map(i=>(1<<((i+1)%5))|(1<<((i+2)%5))))===15);
```
