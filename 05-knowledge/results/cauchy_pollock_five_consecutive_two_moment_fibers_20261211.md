# Five consecutive exact Pollock targets by joining two moment fibers

**Status: proved, sparse exact family.** Infinitely many runs of five consecutive integers are sums of five positive tetrahedral numbers. On the same runs, four targets have witnesses of bounded radius about the nominal center; the fifth needs radius asymptotic to at least half the square root of that center. Repetitions are allowed, as in [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral). No pointwise coverage or literature-priority claim.

## 1. Four separated positions in a single bounded fiber

Write T(x)=(x³−x)/6; for offsets v let S=Σv, Q=Σv², C=Σv³. Expansion gives

    6(ΣT(m+v)−5T(m)) = (3m²−1)S+3mQ+C.

Take Q₀=32264 and Nₘ=5T(m)+16132m. The following four offset lists have exactly S=0, Q=Q₀, C=6j, so they hit Nₘ+j for every m≥128:

| j | offsets |
|---:|:---|
| −1 | −127, −2, 1, 1, 127 |
| 0 | −114, −56, 0, 56, 114 |
| 1 | −127, −1, −1, 2, 127 |
| 3 | −117, −51, 5, 45, 118 |

This is not a widening of the previously [sharp three-consecutive cap within one fixed moment fiber](cauchy_pollock_fixed_moment_three_consecutive_sharp_20261211.md): the gap at j=2 is essential. In fact the complete Q=32264, S=0 integer census has 3072 unordered lists; among |j|≤8 its only cubic residuals are j=−3,−1,0,1,3. The census is not needed for the construction. Split the sorted list into a triple and a pair, index the pair by its sum and square sum, and join on the two missing moments. Each |vᵢ|≤179, and the ordering makes each list occur once.

## 2. A different sum fiber fills the one-hole run

Reuse the norm mechanic of the [four-target predecessor](cauchy_pollock_four_consecutive_sharp_balance_jump_20261211.md), but change the center decoder to the new Q₀. Start (X,Y)=(4,3) and iterate (X,Y)↦(7X+12Y,4X+7Y), taking n≥1. These points satisfy X²−3Y²=−11 with X even and Y odd. Set

    c=(Y−1)/2,  u=X/2,  b=2c+u,  a=b+2,
    A=(2c+1)a+2(c+1)b,  B=2ca+(2c+1)b.

Then u²=3c(c+1)−2, whence ca²−(c+1)b²=c²+c+2. The matrix carrying (a,b) to (A,B) preserves cA²−(c+1)B² by expansion. Thus the offsets

    w=(c−A, c+A, −c−1−B, −c−1+B, 1)

satisfy S=−1 and C=−6c²−6c−1+6[cA²−(c+1)B²]=11. Put Q=Σw² and **m=Q−Q₀**. Substitution gives ΣT(m+w)=Nₘ+2 exactly. The four extreme offsets grow like c², while m grows like c⁴. In particular the five indices in the new witness are distinct and positive for all sufficiently large n. Together with §1 this proves the five-target run [Nₘ−1,Nₘ+3]. The first n≥1 gives m=104232251, Nₘ=943680768685152761570632, w=(−5156,5192,−5055,5017,1).

The shown sequence has Θ(log X) disjoint such runs up to X: c grows like (7+4√3)ⁿ, so Nₘ grows like (7+4√3)¹²ⁿ. This counts just this sequence, not all five-target runs.

## 3. The missing position cannot stay in the small box

For any positive-index witness to Nₘ+2 with S=0, vᵢ≥1−m gives C≥(1−m)Q and hence (2m+1)Q≤3mQ₀+12. Thus Q is bounded by 2Q₀ for sufficiently large m and so is |C|≤Q^(3/2). The exact equation 3m(Q−Q₀)=12−C forces Q=Q₀ for large m. Either the fixed-moment census or the preceding mod-8 mask at S≡0, Q≡0 rules out C/6=2. This excludes every positive witness with index sum 5m, not just bounded ones.

For a witness of radius R≤√m/2−1 about m, Q≤5R² and |C|≤RQ give S∈{0,−1} by dividing the exact equation by 3m²−1 for large m. In the remaining case S=−1, a maximum of Q on the real box slice has four coordinates on box endpoints. For R>1 the endpoints must consist of two of each sign, and the fifth coordinate is then −1. (It suffices to use the larger box with R=√m/2−1.) Hence Q≤4R²+1. But C=3m(m+Q₀−Q)+11 and |C|≤RQ imply Q≥m−R/3, a contradiction. This proves the sharp leading constant 1/2. Indeed the construction has radius

    √m/2 + (√3/2)m^(1/4) + O(1).

To see this, A−B=a+b=2b+2 and √m/2=(A+B)/2+O(1) by squaring, so the excess over √m/2 is c+b+O(1)=(3+√3)c+O(1). Also m^(1/4)=√(8(2+√3))c+O(1). The second-order coefficient is attained here, not proved optimal among all witnesses.

## 4. Exact inverse for the one-singleton chart, and a prime obstruction

Keep the singleton 1 and the integral pair centers c and −c−1, allowing a swap so c≥0. On the S=−1 rail with Q=m+Q₀, the target Nₘ+j requires C=6j−1, equivalently cA²−(c+1)B²=c(c+1)+j. Put d=2c+1. Eliminating the centers gives

    A²+B² = (Q−d²−2)/2,
    d(A²−B²) = (Q+4j−3)/2.

Indeed 2[cA²−(c+1)B²]=d(A²−B²)−(A²+B²). Conversely the two identities imply the required square and cube sums when one recovers integral A,B and c=(d−1)/2. Thus for Q odd, H=(Q+4j−3)/2>0, enumerate only odd divisors d of H with d²≤Q−2. The chart exists exactly when one candidate gives two nonnegative integral squares

    A² = (Q−d²−2+2H/d)/4,
    B² = (Q−d²−2−2H/d)/4,

and their offsets satisfy m+v>0. This tests a **prescribed** center without searching all centers and radii. The candidate d=1 gives B²=−j, so for j>0 and prime H with H²>Q−2 this chart is impossible. In particular at j=2 every sufficiently large prime p gives an excluded center m=2p−Q₀−5. This is an exact obstruction for the displayed singleton, sum, and quotient only, not a missing Pollock target. For simultaneous j=2 and 4 at one center, the nontrivial odd center divisors must divide H and H+4 respectively and are therefore coprime. The two square tests are still necessary.

## Archival transfers, with their limits

- [March S38 directed edge deletion/contraction](https://github.com/eliottcassidy2000/math/commit/c2c45c847adc9a1f8c003c703ff27ee93dd4189a): preserve the type of a contracted object. The marked triple/pair cut uses the same disjoint-support bookkeeping as [Lagrange's current cut dictionary](lagrange_recursive_tournament_operation_triangle_and_four_channel_cut_20261211.md). Here the exact elimination records (p,de) for a pair: interchange loses only order, and the cube sum is p³−3pde. An arc count alone does not record either integer.
- [March S67f Fibonacci quadratic units and norms](https://github.com/eliottcassidy2000/math/commit/9904620682b7ce6fa5ab89ee56baf7430292952a): use the field norm for the outer recurrence and a separate integral norm form for the inner rail. The outer clock preserves −11; it does not preserve the Pollock center. The center is decoded after the inner step.
- [July HYP-5157 window-correlation calculus](https://github.com/eliottcassidy2000/math/commit/bcdbc6d461a85ff5388c46b5c2af549cb0935f88): do not infer a joint cover from coarse marginals. Here the explicit binary support masks on offsets −1 through 3 are 11101 and 00010, whose union is 11111 after decoding exactly the same m. Averaging over moment fibers does not yield that alignment.

- [November S84 audit of narrow windows and correlated faces](https://github.com/eliottcassidy2000/math/commit/be230312d4853eb91f0f1d21c548a24ad02a5d35): keep the narrow box as its own regime rather than infer from a global count. Here an exact convex-slice bound, not a random missing-position model, forces a jump at the middle hole.

Next test: find a four-hit bounded moment fiber with distinct indices in each witness, or use the simultaneous shifted-divisor system to fill a second nearby gap at the same prescribed center. Neither a second norm represented somewhere nor agreement mod a modulus gives the required same-center lift.

## Exact replay (JavaScript)

```js

function replay(Q0, flat, count=64) {
  const sum=(xs,f)=>xs.reduce((r,x)=>r+f(x),0n), T=x=>(x*x*x-x)/6n;
  const ok=x=>{if(!x) throw Error("certificate failure")};
  for (const [j,v] of flat) {
    ok(sum(v,x=>x)===0n && sum(v,x=>x*x)===Q0 && sum(v,x=>x*x*x)===6n*j);
  }
  let X=4n,Y=3n,last=0n,first=null,checks=0;
  for(let k=0;k<count;k++){
    [X,Y]=[7n*X+12n*Y,4n*X+7n*Y];
    ok(X*X-3n*Y*Y===-11n);
    const c=(Y-1n)/2n,b=2n*c+X/2n,a=b+2n;
    const A=(2n*c+1n)*a+2n*(c+1n)*b, B=2n*c*a+(2n*c+1n)*b;
    ok(c*A*A-(c+1n)*B*B===c*c+c+2n);
    const w=[c-A,c+A,-c-1n-B,-c-1n+B,1n];
    const Q=sum(w,x=>x*x),m=Q-Q0,N=5n*T(m)+(Q0/2n)*m;
    ok(m>last+4n && sum(w,x=>x)===-1n && sum(w,x=>x*x*x)===11n);
    ok(new Set(w).size===5);
    if(first===null) first=[m,N];
    last=m;
    for(const [j,v] of [...flat,[2n,w]]){
      ok(v.every(x=>m+x>0n) && sum(v,x=>T(m+x))===N+j);
      checks++;
    }
  }
  return {checks,first:first.map(String)};
}
function census(Q) {
  const M=new Map(), L=Math.floor(Math.sqrt(Q)), K=Q+1;
  for(let d=-L;d<=L;d++) for(let e=d;e<=L;e++){
    const q=d*d+e*e, p=d+e;
    if(q>Q)continue;
    const k=p*K+q;
    if(!M.has(k))M.set(k,[]);
    M.get(k).push([d,e]);
  }
  let total=0,near={};
  for(let a=-L;a<=L;a++) for(let b=a;b<=L;b++) for(let c=b;c<=L;c++){
    const q=Q-a*a-b*b-c*c;
    if(q<0)continue;
    for(const [d,e] of M.get((-a-b-c)*K+q)??[]){
      if(d<c)continue;
      total++;
      const j=(a**3+b**3+c**3+d**3+e**3)/6;
      if(Math.abs(j)<=8)(near[j]??=[]).push([a,b,c,d,e]);
    }
  }
  return {total,near};
}

const flat=[[-1n,[-127n,-2n,1n,1n,127n]],[0n,[-114n,-56n,0n,56n,114n]],
            [1n,[-127n,-1n,-1n,2n,127n]],[3n,[-117n,-51n,5n,45n,118n]]];
function pairSquares(Q,j,d){
  const H=(Q+4n*j-3n)/2n;
  if (Q%2n!==1n || H<=0n || d<=0n || d%2n!==1n || H%d || d*d>Q-2n)
    return null;
  const h=Q-d*d-2n, z=2n*H/d;
  if(h<z || (h+z)%4n || (h-z)%4n)return null;
  return [(h+z)/4n,(h-z)/4n];
}
const run=replay(32264n,flat), bank=census(32264);
let X=4n,Y=3n;
for(let k=0;k<64;k++){
  [X,Y]=[7n*X+12n*Y,4n*X+7n*Y];
  const c=(Y-1n)/2n,b=2n*c+X/2n,a=b+2n;
  const A=(2n*c+1n)*a+2n*(c+1n)*b, B=2n*c*a+(2n*c+1n)*b;
  const Q=2n*(A*A+B*B)+Y*Y+2n;
  const pair=pairSquares(Q,2n,Y);
  if(!pair||pair[0]!==A*A||pair[1]!==B*B)throw Error("inverse failed");
}
for(const p of [101n,1009n,10007n,100003n,1000000007n]){
  for(let d=2n;d*d<=p;d++)if(p%d===0n)throw Error("not prime");
  const Q=2n*p-5n;
  if(pairSquares(Q,2n,1n)!==null||pairSquares(Q,2n,p)!==null)
    throw Error("prime exclusion failed");
}
if(run.checks!==320||run.first[0]!=="104232251"||bank.total!==3072||
   Object.keys(bank.near).map(Number).sort((a,b)=>a-b).join()!=="-3,-1,0,1,3")
  throw Error("unexpected replay");
```
