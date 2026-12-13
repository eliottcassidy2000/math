# Heterogeneous pairs force the Erdős–Straus antipode

The [cylindrical divisor walk](https://github.com/eliottcassidy2000/math/blob/a12a308b50c144b9cfe0d41998ade60990f92938/research/erdos-straus-cylindrical-divisor-walk-safe-prime-gate.md) records the possible divisors of a residual square after a first denominator is fixed. Its old count-only threshold can be improved by more than the two previously classified boundary levels. The improvement is computed by a matching, not by choosing a favorable basis or registering a new modulus.

## Matching certificate

Let the reduced residual be (k/N), with (k=2L+1) prime and (L) an odd prime. A splitting into two unit fractions is equivalent to finding a divisor (d | N²) with (d ≡ −N (mod k)): then the denominators are ((N+d)/k) and ((N+N^2/d)/k). Start at (d=N). Each occurrence of a prime dividing (N) independently contributes the negative, zero, or positive of its log in the cyclic unit group. This realizes precisely all divisors of (N^2), with no independence assumption on distinct primes or multiplicities.

Use the group coordinates (C_2 × F_L), where the target is (1,0). A factor with step (1,0) is an immediate success. Ignore (0,0). Let (U ≥ 1) count primitive steps (1,a), and (V) count nontrivial square steps (0,c), keeping multiplicities. Color each primitive occurrence by its sign class ({a,-a}) and let (C) be the largest color count. Put
```
u=2⌊(U-1)/2⌋+1,qquad M=min(⌊ U/2⌋, U-C),qquad D=u+2V+2M.
```
The odd fiber contains at least (min(L,D+1)) reachable residues. In particular, **(D ≥  L) certifies the chosen first denominator.**

Pair occurrences with as many unlike-color pairs as possible. There are (M): no matching can exceed either (⌊ U/2⌋) or (U-C); if (C ≥ ⌈ U/2⌉) pair each minority occurrence with a majority occurrence, and otherwise split the sorted color list into halves (discard one if odd) and pair opposite positions. Pair the remaining occurrences arbitrarily, leaving a singleton when (U) is odd.

- An even pair with projections (a,b) contributes (0,±(a+b),±(a-b)), giving three residues for like colors and five for unlike colors.
- If (U) is odd, use the singleton as the only odd block, with choices (± a). If (U) is even, designate any one pair as odd. Its choices (± a,± b) give two residues for like colors and four for unlike colors. In either parity each unlike pair gives two additional residues.
- A square occurrence contributes (0,± c), giving three residues.

All blocks have disjoint occurrence supports. Their sets add in F_L; repeated [Cauchy–Davenport](https://www.math.ksu.edu/~cvs/cochrane_ostergaard_spencer-cauchy_davenport.pdf) bounds the sumset size by at least the minimum of (L) and one plus the sum of the block sizes minus one per block. That sum of increments is (D). This is the opening of extra endpoints caused by differently directed moves in a two-sheet cylinder. The [last-two-shell classification](https://github.com/eliottcassidy2000/math/blob/ab045c8c9a55b683580486d12019db559d8fdf11/research/erdos_straus_safe_prime_two_boundary_shells_20261213.md) also uses off-axis square steps and remains stronger in those special cases; here the matching can save four or more, and does not inspect square directions.

**Sharpness from (U,V,M) alone.** For (L ≥ 5), assign (U-M) primitive steps integer lift 1, the other (M) lift 3, and all squares lift 2 in (C_{2L}). These realize the same matching size (M) (the primitive sign classes of 1 and 3 are distinct). Every odd sum lifts to an odd integer of absolute value at most (D): for even (U) at least one primitive step is omitted, at cost at least one. If (D<L), none of these integers can be (L mod 2L). This is a sharp threshold for the numerical summary, not a classification of all failing charts.

## Arithmetic example beyond the last two shells

Set (p=2777), (x=700), (k=4x-p=23), (N=px). The factor occurrences (2,2,5,5,7,2777) have logs (2,2,1,1,19,7) in base 5 modulo 23. The four primitive occurrences can be paired unlike twice. The old budget was (3+2 × 2=7), four short of (L=11); the two pairs supply the missing four. The divisor (d=12250) gives
```
4/2777 = 1/700 + 1/85050 + 1/13496220.
```
Neither this certificate nor its sharpness guarantees a successful first denominator for every prime (p).

## When the two residual denominators must be nested

The recent [divisible-pair search](https://github.com/eliottcassidy2000/math/blob/f976a9ebdeea3b2ba4f6f02f72dd304a3b7b7b7a/research/erdos_straus_divisible_pair_census_20261213.cjs) motivates asking for one residual denominator to divide the other. Here the exact ratio is z/y = N/d. Swapping y and z if needed, this is equivalent to d | N. In graph terms this is the **one-sided** walk: each prime occurrence can contribute zero or the negative of its log, not both signs. For the chart N=px, with p prime, p not dividing kx, both residual denominators are divisible by p exactly when the occurrence of p is left unmoved: v_p(d)=1. This follows by applying the two denominator formulas modulo p. Thus the nested, two-multiple residual pair amounts to a one-sided antipode using only the occurrences of factors of x. The mixed-pair theorem above is two-sided and does not prove that stricter condition.

## Exact replay

Checks 21,334 signed multisets in the indicated finite ranges, including 3,072 that the matching certifies beyond the old budget, and 17,453 reconstituted sharp examples below the threshold (not all distinct).

```js
const assert = (x,msg) => { if (!x) throw Error(msg) };
function bound(L,A,S) {
  const U=A.length, f=new Map();
  for(const a of A) {const b=Math.min(a%L,L-a%L);f.set(b,(f.get(b)||0)+1);}
  const M=Math.min(U>>1,U-Math.max(0,...f.values()));
  return [U-(U%2===0)+2*S.length+2*M,M];
}
function exact(L,A,S) {
  const q=2*L; let r=new Set([0]);
  for(const c of [...A,...S]) {
    r=new Set([...r].flatMap(x=>[x,(x+c)%q,(x+q-c)%q]));
  }
  return [Array.from(r).filter(x=>x%2===1).length,r.has(L)];
}
let tested=0,extra=0,sharp=0;
for(const L of [3,5,11,23]) {
  function go(start,A,S) {
    if(A.length) {
      const B=A.length-(A.length%2===0)+2*S.length;
      const [D,M]=bound(L,A,S), [size,hit]=exact(L,A,S);
      assert(size>=Math.min(L,D+1),'support bound');
      assert(D<L || hit,'hit');
      tested++;extra+=Number(B<L&&D>=L);
      if (L>=5&&D<L) {
        const exA=Array(A.length-M).fill(1).concat(Array(M).fill(3));
        assert(!exact(L,exA,Array(S.length).fill(2))[1],'sharp model');
        sharp++;
      }
    }
    if(A.length+S.length===(L<23?6:4))return;
    for(let j=start;j<L;j++)go(j,j%2?[...A,j]:A,j%2?S:[...S,j]);
  }
  go(1,[],[]);
}
const p=2777n,x=700n,k=23n,N=p*x,d=12250n,y=85050n,z=13496220n;
for(let j=2n;j*j<=p;j++)assert(p%j!==0n,'prime');
assert((k*y-N)===d && (k*z-N)*d===N*N,'factor rectangle');
assert(4n*x*y*z===p*(x*y+x*z+y*z),'reciprocals');
assert(bound(11,[1,1,19,7],[2,2])[0]===11,'fixture');
console.log({tested,extra,sharp});
```


## One-sided divisor walk: sharp fiber growth and exact boundary rescue

Let q=2m+1 be prime with m an odd prime. Fix a prime p≡1 mod 4 and x=(p+q)/4, with q<3p and p≠q. Let D be the residues of actual divisors of x modulo q. Write primitive-root logs in C₂×F_m, with sign in C₂. Discard factors of residue 1 and assume no factor is −1 (such a factor immediately supplies nested Type II). Let t≥1 count nonsquare factor occurrences, s count nonidentity square occurrences, both with multiplicity. **Each sign fiber of D has size at least min(m,ceil(t/2)+s).** If ceil(t/2)+s≥m, both nested types exist at this same x.

**Proof.** Each occurrence can be used or not. Reserve one nonsquare when t is odd or two when t is even, giving at least one point in each fiber. Pair the rest. For pair projections a,b with a+b≠0 in F_m, choose neither or both: the even translation expands each proper fiber by one or more. If a+b=0, choose one of a and −a: the two distinct shifts from the opposite old fiber expand the lower bound by at least one. Nonzero translations cannot preserve a proper nonempty set in the prime cyclic group. Each nonidentity square then expands each fiber by one more until it is full.

**Sharpness from counts alone.** Use primitive log lifts ±1 and square lifts ±2. With K=ceil(t/2)+s<m, choose the signs so the odd reachable integers have floor(K/2) negative odds and ceil(K/2) positive odds packed next to zero. For the negative side assign a=min(ceil(t/2),floor(K/2)) to primitives, using min(t,2a) negative primitive copies, and the rest to negative squares. This produces exactly K odd points, none at ±m. Thus the nested Type II target is absent. These are abstract sharp profiles, not assertions about all arithmetic realizations.

### One below threshold, complement gives an exact rescue rule

Put N=px. The factor rectangle is (qy−N)(qz−N)=N². The nested residual y|z is exactly a positive factor d=qy−N with d|N and d≡−N mod q. For u|x, use d=N/u for Type II with u≡−1; use d=x/u for Type I with u≡−p⁻¹. In Type I the first of the two residual denominators is p-free and the second a multiple of p, with ratio p·u. This mixed-class nested pair is distinct from the earlier Type I search requiring nesting in the p-free class. See the [divisor chart](https://github.com/eliottcassidy2000/math/commit/3c226a51717d113d1a66873e5442396d270348c0) and terminology in [Elsholtz–Tao](https://arxiv.org/abs/1107.1010).

Suppose ceil(t/2)+s=m−1 and nested Type II fails. The odd fiber's unique hole is −1. If t is even, x and p=4x mod q are squares, so the Type I target lies in that same fiber. Both fail exactly when p≡1 mod q. If t is odd, complement u↦x/u swaps fibers and the even fiber's unique hole is −x. Both fail exactly when px≡1, or 4x²≡1 mod q. That means p is the nonsquare among ±2 mod q. These congruences classify when Type I fails **given** Type II failure, not the initial Type II failure.

- q=11, p=853, x=216=2³·3³ has t=3,s=3. The nested residuals are (17060,921240) for Type II, ratio 54; (16752,128605104) for Type I, ratio 7677.
- q=11, p=277, x=72=2³·3² has t=3,s=2. Both nested tests miss at x, but (72,6648,2493) is a Type II solution whose residual ratio is 8/3. This is a literal one-sided versus two-sided separation.

### Replay of the one-sided threshold

This checked 253,802 profiles, 55 boundary misses and 642 sharp examples. The fixtures also verify by integer cross-multiplication.

```js
const mod=(x,n)=>(x%n+n)%n;
function reach(seq,m){
 const R=new Set([0]);for(const a of seq)for(const z of [...R])R.add((z+a)%(2*m));
 return R;
}
let checked=0,critical=0,sharp=0;
for(const [q,m,g,depth] of [[7,3,3,8],[11,5,2,9],[23,11,5,5],[47,23,5,4]]){
 let a=1,L=0;while(a!==4){a=a*g%q;if(++L>=q)throw Error("generator");}
 function scan(start,v,t,s,X){
  if(t){
   checked++;const R=reach(v,m),b=Math.min(m,Math.ceil(t/2)+s);
   const odd=[...R].filter(x=>x%2).length;
   if(Math.min(odd,R.size-odd)<b)throw Error("fiber");
   if(b===m-1&&!R.has(m)){
    critical++;const P=mod(L+X,2*m);
    const fail=t%2?mod(P+X,2*m)===0:P===0;
    if(R.has(mod(m-P,2*m))===fail)throw Error("rescue");
   }
  }
  if(v.length===depth)return;
  for(let x=start;x<2*m;x++)if(x!==m)
   scan(x,[...v,x],t+x%2,s+1-x%2,mod(X+x,2*m));
 }
 scan(1,[],0,0,0);
 for(let t=1;t<=2*m;t++)for(let s=0;Math.ceil(t/2)+s<m;s++){
  const K=Math.ceil(t/2)+s,A=Math.floor(K/2),a=Math.min(Math.ceil(t/2),A);
  const v=Math.min(t,2*a),b=A-a;
  const seq=Array(t-v).fill(1).concat(Array(v).fill(2*m-1),
    Array(s-b).fill(2),Array(b).fill(2*m-2));
  const R=reach(seq,m);
  if(R.has(m)||[...R].filter(x=>x%2).length!==K)throw Error("sharp");sharp++;
 }
}
if(String([checked,critical,sharp])!=="253802,55,642")throw Error("counts");
```

