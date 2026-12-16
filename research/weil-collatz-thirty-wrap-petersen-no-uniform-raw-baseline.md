# The 30-wrap Petersen template cannot implement its own flip supports by a common parity calibration

The [30-wrap support-only bank](https://github.com/eliottcassidy2000/math/blob/f48e4aea600b655a4541dd66407319269e13e28b/research/petersen-one-triple-query-six-adaptive-class-reads.md) finds a seven-read fixed class decoder assuming a literal read returns the named flip support. On the **first stated rooted layout**, for either rail and all sufficiently large compatible root orders, **no nonempty flip support below the 30-wrap product cap has a baseline constant across scales**. In particular none of the seven listed reads can be made into the claimed incidence query by subtracting a single common bit. This checks arbitrary real products in the aperture before requiring a shared multiplication cell. For actual product parity, the common extra term P mod 2 does not change the conclusion.

## Exact common-frame sweep

Write the smaller orders as m_i=(a_i M+d_i)/b_i, and larger orders as m_i+12. Fix a common denominator D of all b_i and put A_i=D a_i/b_i, B_i=D d_i/b_i. Reflect to the other rail by replacing d_i with 12(a_i−b_i)−d_i as in the [exact strip sieve](https://github.com/eliottcassidy2000/math/blob/a9ba8957ee08017ea4ec5b79aad9880b48dec6c1/research/collatz-petersen-third-strip-exclusion-through-32.md). The ordered breakpoints of the two floors at scale i, expressed as P=(sM+u)/D, are the lexicographic pairs

    (s,u) = (j A_i, j(B_i+12 f D)),   f=0,1.

For fixed j≤31 these breakpoints sort lexicographically once M is large. Between successive breakpoints both floor masks are constant. At a breakpoint, with u the included lower endpoint of the new interval, the quotient for side f is

    floor(s/A_i) − [A_i divides s and (s/A_i)(B_i+12 fD)>u].

For actual integer products, since all table orders are odd, the residue parity is this quotient's parity XOR the common product parity. Thus a nonempty flip mask can be an incidence rule with a common lower-side calibration only when all the smaller quotients have one parity. Deleting breakpoints at or above P=31M implements the cap; endpoints at exactly 31M are excluded. At this layout no wrap above 31 can enter below the cap for sufficiently large M, and all scales have leading ratio at least one.

## Reproducible finite check

The exact sweep has 390 distinct breakpoints on each rail. At the seven support masks of the proposed fixed bank, the possible smaller quotient masks in decimal (bit i means scale i) are:

| Support | Smaller masks, on either rail |
|---|---|
| {0,2} | 910 |
| {0,3} | 213 |
| {2,5} | 344, 506 |
| {3,6} | 481, 993 |
| {5,6} | 837 |
| {1,4,9} | 804 |
| {1,7,8} | 1008 |

```js
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],
 [156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const gcd=(a,b)=>b?gcd(b,a%b):a;
const D=Z.reduce((v,[a,b])=>v*b/gcd(v,b),1);
const target=[5,9,36,72,96,530,386];
const want=[[910],[213],[344,506],[481,993],[837],[804],[1008]];
for(const rail of [0,1]){
 const z=Z.map(([a,b,d])=>[D*a/b,D*(rail?12*(a-b)-d:d)/b]);
 const points=new Map(), got=target.map(()=>new Set());
 for(const [a,b] of z)for(let j=1;j<=31;j++)for(let f=0;f<2;f++){
   const s=j*a,u=j*(b+12*f*D);
   if(s<31*D||s===31*D&&u<0)points.set([s,u].join(),[s,u]);
 }
 if(points.size!==390)throw Error("sweep count");
 for(const [s,u] of points.values()){
   let lower=0,upper=0;
   for(let i=0;i<10;i++){
     const [a,b]=z[i],j=Math.floor(s/a);
     const q=f=>j-Number(s%a===0&&j*(b+12*f*D)>u);
     lower|=(q(0)&1)<<i;upper|=(q(1)&1)<<i;
   }
   const support=lower^upper,k=target.indexOf(support);
   if(support&&(lower===0||lower===1023))throw Error("uniform baseline");
   if(k>=0)got[k].add(lower);
 }
 if(JSON.stringify(got.map(S=>[...S].sort((a,b)=>a-b)))!==JSON.stringify(want))
   throw Error("baseline census");
}
```

The [CRT realization of finite query matrices](https://github.com/eliottcassidy2000/math/blob/7173975df62129a221c2506b8a806fd1023525cc/research/collatz-literal-merger-products-realize-finite-query-matrices.md) achieves a common raw baseline at a larger aperture; this is not a general impossibility theorem. Nor does the result rule out a decoder using the full ordered pair of raw masks, a different root layout, or additional calibration cells. It rules out substituting these flip-support rows for raw incidence rows by a global bit complement.
