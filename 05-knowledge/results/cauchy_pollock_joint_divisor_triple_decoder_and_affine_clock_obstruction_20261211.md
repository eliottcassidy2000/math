# An exact divisor-triple decoder for the two Pollock escapes

**Proved in the median-locked chart.** Its two escaped targets cannot synchronize by affine polynomial shifts, and a finite exact census finds no common center for |k₂|,|k₄|≤10,000 even without imposing a radius bound. When the two witnesses share their doubled pair center, just nine ordered shift phases survive mod9. These are statements about this chart, not about arbitrary five-term representations.

## 1. The three factor roles are symmetric until decoding

Use T(x)=(x³−x)/6, Q₀=32264, Nₘ=5T(m)+16132m. The [median-locked normal form](cauchy_pollock_sixth_root_individual_balance_joint_three_fourteenths_20261211.md) for the jth position, j=2 or 4, has offset sum S=−1, square sum Q=m+Q₀+k, and median s=4k−1 in the narrow-radius reduction. After translating by k its four outside coordinates are a±u and −a±v, along with 5k−1, where W=2a>0 is an integer. The jump polynomial is

    P_j(k)=2j+32259k+25k²−40k³.

Write f=|u−v| and g=u+v. These are positive integers, with g≥f, and u,v are determined by (f,g) and the sign of P_j. The exact moment equations become

    W f g=|P_j(k)|,
    m=W²+f²+g²+20k²−9k+1−Q₀,
    W+f+g≡0 mod2.                                      (1)

Conversely any positive factor triple meeting (1) gives literal offsets: choose one member as W, sort the other two as f,g, set (u,v)=((g±f)/2,(g∓f)/2) with sign chosen to match P_j, and subtract k from the translated five offsets. The parity condition ensures integral offsets, and direct substitution proves the target once all five indices are positive. The reconstruction need not itself keep 4k−1 as the literal median when the radius is wide; allowing it is a safe larger chart for the exclusion below. In narrow boxes W is the unique asymptotically largest factor, because f,g are smaller radial deviations. Thus the symmetric triple can first be treated as unmarked and its physical W role restored on decoding.

This is the exact analogue of using two factorizations of a difference of squares in [Ramanujan's square-sum four-cycle calculation](ramanujan_square_sum_four_cycle_parity_scale_law_20261211.md), but the product here is a cubic **depending on the shift**. A square-sum cycle count does not align those two cubics.

## 2. Nine exact joint phases with a shared W

When the witnesses fit the narrow common regime, [integer square spacing](cauchy_pollock_joint_balance_nine_fortieths_cubic_elimination_20261211.md) makes W the same in both. Already mod3, P₄ is always a unit, so all three factors of that side are units, in particular W is a unit. For three units modulo9 their squares are 1+3a. Hence their square sum is congruent to their squared product plus 2. This gives the +4 center address exactly as

    m ≡ P₄(l)²+20l²−9l+3−Q₀ mod9.

For +2 the same formula holds when k is 0 or 1 mod3. When k≡2 mod3, P₂ is divisible by 3. Since W is a unit and +4 cannot have m≡0 mod3, both the other +2 factors must be divisible by 3, so k≡5 mod9. In that case the +2 square sum of the three factors is just W² mod9 and the matched +4 phase forces W≡4 or 5 mod9.

Here is the complete mod9 table for (1) with one W, computed independently again in the replay. It is **both necessary and sufficient modulo9 for these raw factor equations**, not for integer witnesses or even all higher 3-adic depths:

| k₂ mod9 | k₄ mod9 | m mod9 | W mod9 |
| --- | --- | --- | --- |
| 1 | 5 | 7 | any unit |
| 4 | 1,2,4,7 | 4 | any unit |
| 5 | 0,3,6 | 5 | 4 or 5 |
| 7 | 8 | 1 | any unit |

For the unit cases, once W and the product are fixed one can take f=1 and solve for the remaining unit g; the square sum is then forced as above. For the nonunit case f,g both multiples of 3 are available modulo9 and their product vanishes there. Thus the tabulation does not infer that a restriction is absent from failure to see an example. At higher depth, for a fixed unit W, the literal tests are that Q_f±2P_j(k)/W are squares, where Q_f=m−W²−20k²+9k−1+Q₀; they are the squares of f±g up to signs. This is a usable next local test, not an assertion that every displayed coarse phase lifts.

## 3. Why affine polynomial clocks cannot synchronize

The cubics P₂ and P₄ are irreducible over ℚ: their reductions have no root modulo 11 and 3, respectively, and the cubic coefficients remain units. Thus each remains irreducible after any nonconstant rational affine substitution for k.

Suppose in each chart k_j is a nonconstant affine polynomial in one integer parameter, and the three integer factors are given by rational functions of that parameter at infinitely many common integer values. Such a rational function must be a polynomial: divide off the rational polynomial part, whose values on integers have bounded denominators, and the remaining proper rational function tends to zero. If the total is integral infinitely often, the remaining rational part must vanish at those infinitely many points and hence identically.

For each j the product identity, after fixing its eventual sign, forces two factors to be constant and the remaining one to be a scalar multiple of P_j(k_j). Call the varying cubic factor A_j(t). If the center polynomials agreed, A₂²−A₄² would have degree at most two. For two cubics this is possible only when A₂=±A₄ identically: otherwise the sum or difference has degree three, and the other has degree at least zero. Subtract the constant squared factors. The remaining identity is

    (k₂−k₄)(20(k₂+k₄)−9)=constant.

With both shifts nonconstant, it forces k₂=k₄ or k₂+k₄=9/20 identically. The second is impossible at integral shifts. The first would make P₂ and P₄ proportional after the same substitution, contrary to their identical leading coefficient and distinct constants. If one shift is constant, its product is a nonzero constant and all factors must be constant, so no unbounded common family arises that way either. The same degree argument works for nonconstant polynomial shifts of any degrees if the two substituted cubics remain irreducible; that is a conditional extension, not a general irreducibility claim.

Thus an unbounded algebraic construction must leave this affine factor model. This is a scope restriction even if every local gate passes.

## 4. Exact bounded enumeration

For k from −10,000 to 10,000 on each side, factor |P_j(k)|, enumerate unordered triples, apply the parity condition, then check the literal recovered positive indices. The two banks have respectively **1,280,491 and 1,076,426** different centers m≥128, with **no intersection**. The underlying counts of (shift,unordered-triple) witnesses are 1,280,495 and 1,076,427. Multiple roles of W for the same triple are not counted as separate witnesses here; at least one role must recover positivity. There is no radius cutoff in this finite result. The replay uses integer factorization and BigInt square sums; all products being factored are smaller than 2⁵³, so Number divisibility and quotient checks are exact. This is not a uniform statement in k.

## Fresh archival transfers and the next test

- [Session 147 square-sum tripartitions](https://github.com/eliottcassidy2000/math/commit/39f6466a0a4ec6bfcb9bb4a7eba6e6794cb5f4f7) separated a marked common-neighbor obstruction from graph connectivity. The new four-cycle note makes an exact factor-pair mechanism available; here the three roles must still decode literal offsets.
- [July bounded primitive-denominator lemma](https://github.com/eliottcassidy2000/math/commit/c856664395158610973a07913e1645a0cd77a939) reduces a continuous tight case to finite arithmetic candidates. This chart likewise has exact divisors of P_j, not a heuristic count over all integer boxes.
- [Square-sum divisor grids and Pythagorean axes](https://github.com/eliottcassidy2000/math/commit/198a149cb967f52974515a79797a2f215c66a50b) preserves which arithmetic edges a model realizes. Here (1) preserves the moments and recovers integral indices, whereas the displayed mod9 projection preserves only candidate phases.

Euler's seam-histogram and the newer minimum-trade results motivated checking the **joint** shift phases with one W rather than the two separate residue images. The actual-prime budget and Erdős work are distinct problems, not sources of an integer reconstruction. Next: build a nonlinear pair of integer clocks that meets (1) at one m, or pin actual W and lift the two square tests together instead of enlarging a marginal count. Pollock's conjecture and a wider shared integer construction remain open.

## Exact replay
```js

function replay(H=10000){
 const B0=32259, P=(j,k)=>2*j+B0*k+25*k*k-40*k*k*k;
 const bound=Math.ceil(Math.sqrt(40*H**3+25*H*H+B0*H+10)),sieve=new Uint8Array(bound+1),pr=[];
 for(let p=2;p<=bound;p++)if(!sieve[p]){pr.push(p);for(let u=p*p;u<=bound;u+=p)sieve[u]=1;}
 function divisors(n){let a=[1];for(const p of pr){
  if(p*p>n)break;if(n%p)continue;const old=a.slice();let t=1;
  while(n%p===0){n/=p;t*=p;for(const x of old)a.push(t*x);}
 }if(n>1){for(const x of a.slice())a.push(n*x);}return a.sort((x,y)=>x-y);}
 const counts=[0,0],A=new Set,B=new Set,shared=new Set();let first=null;
 for(const j of [2,4])for(let k=-H;k<=H;k++){
  const p=P(j,k),n=Math.abs(p);if(!n)throw Error("zero cubic");const d=divisors(n);
  const u0=BigInt(20*k*k-9*k+1-32264);
  for(let i=0;i<d.length;i++){
   const a=d[i];if(a*a*a>n)break;const q=n/a;
   for(let u=i;u<d.length;u++){
    const b=d[u];if(b*b>q)break;if(q%b)continue;const c=q/b;
    if((a+b+c)%2)continue;
    const m=BigInt(a)**2n+BigInt(b)**2n+BigInt(c)**2n+u0;if(m<128n)continue;
    const all=[a,b,c];
    const ok=all.some((w,i)=>{
      const [f,g]=all.filter((_,j)=>j!==i), u=(g+(p>0?f:-f))/2,v=(g-(p>0?f:-f))/2,
      x=[w/2+u-k,w/2-u-k,-w/2+v-k,-w/2-v-k,4*k-1];
      return x.every(t=>Number.isInteger(t)&&BigInt(t)+m>0n);
    });
    if(!ok)continue;
    counts[j/2-1]++;(j===2?A:B).add(m);
    if(j===4&&A.has(m)){shared.add(m);if(!first||m<BigInt(first[0]))first=[String(m),k,all];}
   }
  }
 }
 return {H,counts,centers:[A.size,B.size],shared:shared.size,first};
}

function checkPhase(){
 const M=9, f=x=>(x%9+9)%9, P=(j,k)=>f(2*j+32259*k+25*k*k-40*k*k*k);
 const T=Array.from({length:2},()=>Array.from({length:9},()=>new Set()));
 for(let j=2;j<=4;j+=2)for(let k=0;k<9;k++)for(let w=0;w<9;w++)
  for(let a=0;a<9;a++)for(let b=a;b<9;b++){
   let p=f(w*a*b);if(p!==P(j,k)&&f(-p)!==P(j,k))continue;
   T[j/2-1][k].add(w*M+f(w*w+a*a+b*b+20*k*k-9*k+1-32264));
  }
 const phases=[];
 for(let k=0;k<9;k++)for(let l=0;l<9;l++){
  const z=[...T[0][k]].filter(a=>T[1][l].has(a)).sort((a,b)=>a-b);
  if(z.length)phases.push([k,l,[...new Set(z.map(a=>a%9))],[...new Set(z.map(a=>Math.floor(a/9)))]]);
 }
 if(phases.map(a=>a.slice(0,3).join(":")).join()!=="1:5:7,4:1:4,4:2:4,4:4:4,4:7:4,5:0:5,5:3:5,5:6:5,7:8:1")
   throw Error("phase table");
 for(const [j,p] of [[2,11],[4,3]])for(let k=0;k<p;k++)
   if((2*j+32259*k+25*k*k-40*k*k*k)%p===0)throw Error("cubic root");
 return phases;
}

console.log(checkPhase(),replay());
```
