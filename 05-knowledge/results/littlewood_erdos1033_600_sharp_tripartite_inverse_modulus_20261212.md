# The sharp inverse modulus for recovering a tripartite book

December 12, 2026. This sharpens [Hadamard's fixed-density comparison](https://github.com/eliottcassidy2000/math/blob/ce6a914cca89fc73cb85d13e7d94fab54c90e2b2/05-knowledge/results/hadamard_erdos1033_600_tripartite_fixed_density_book_range_20261212.md) for Erdős #1033 and #600. It concerns complete tripartite graphs, not the sparse fixed-cap limits.

Fix order n and edge count m > n²/4. Set d = √(n²−3m)/3. The largest book widths B,B′ lie between n/3+d and n/3+2d. Let s = |B′−B| and D = |t′−t|, where t counts triangles. Then the exact weighted range at fixed s is

```
s²(3d+s) ≤ D ≤ s(3d−s)²,     0 ≤ s ≤ d.
```

Both endpoints are attained for every s in the weighted model. The lower endpoint uses the smallest width n/3+d as one endpoint, and the upper uses the largest width n/3+2d. All intermediate triangle-count differences occur. For integer part sizes these are bounds, and the sharp uniform constants are witnessed by integer families.

## Proof

The centered part sizes are roots of Y³−3d²Y−(t−nm/3+2n³/27). In particular t = nm/3−2n³/27 + u³−3d²u when u=B−n/3. If the other centered book width is u+s, then

```
D = s(3u²+3us+s²−3d²),     d ≤ u ≤ 2d−s.
```

For s>0 this is strictly increasing in u; substituting the endpoints proves both bounds. Hadamard's full interval for the largest root ensures each u represents a positive real tripartition. For s=0 both bounds are zero, including the balanced case d=0.

Consequences:

1. Because d≥s, the best density-independent estimate is `s ≤ (D/4)^(1/3)`. Equality holds on (a,a+3d,a+3d) and (a+d,a+d,a+4d) for positive integer a,d.
2. At fixed d>0 the best possible inverse modulus is the nonnegative solution of `D=s²(3d+s)`, when 0≤D≤4d³. Thus the inverse has square-root sensitivity near the repeated largest part. The opposite endpoint, where the two smaller parts coincide, has finite slope `dB/dt=1/(9d²)` instead. The cubic exponent is a uniform statement as d tends to zero, not the local singularity at a fixed density.

## Exact integer replay

The test uses `E=n²−3m=9d²` to eliminate square roots and cross-checks 6422 distinct-width pairs through n=100. It finds 486 lower and 495 upper equalities; the weighted proof above is independent of the test.

```js
function verify() {
let pairs=0, lower=0, upper=0;
for(let n=3;n<=100;n++){
 const buckets=new Map();
 for(let x=1;x<=n/3;x++)for(let y=x;y<=(n-x)/2;y++){
   const z=n-x-y,m=x*y+x*z+y*z;
   if(4*m<=n*n)continue;
   const E=n*n-3*m,t=x*y*z,L=buckets.get(m)||[];
   for(const [w,h] of L){
     const s=Math.abs(z-w),D=Math.abs(t-h);
     if(!s){if(D)throw Error("root not unique");continue;}
     const P=D-s**3,Q=s*(E+s*s)-D;
     if(s*s*9>E||P<0||P*P<E*s**4||Q<0||Q*Q<4*E*s**4)
       throw Error(JSON.stringify({n,m,s,D}));
     lower+=Number(P*P===E*s**4);
     upper+=Number(Q*Q===4*E*s**4);
     pairs++;
   }
   L.push([z,t]);buckets.set(m,L);
 }
}
if(!(pairs&&lower&&upper))throw Error("empty test");
return {pairs,lower,upper};
}
console.log(verify());
```
