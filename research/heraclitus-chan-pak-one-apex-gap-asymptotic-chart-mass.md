# One-apex endpoint gap: asymptotic chart mass and a linear census

Use the [complete two-Ferrers-shore chart](https://github.com/eliottcassidy2000/math/blob/521894a110ccb23a0da515ef348b7c907b387a1b/research/chan-pak-all-one-apex-width-gap-complete-census.md). At N=2^r, the gap has 3N/4−1 odd target counts; all one-apex realizations are covered by
```
f_z(x,y)=N(x−y)−R(x)+R(y)−xy−J(x)−J(y)−z(ceil(x/2)+ceil(y/2)),
0≤x,y<N/2, z∈{0,1},      3N/2 < f_z(x,y)<9N/4.
```
Here R reverses r−1 bits and J(2u)=J(u), J(2u+1)=J(u)+ceil(u/2). The **number of parameter triples**, counting multiplicities, is
```
(3/2) log(3/2) · N + o(N).
```
Consequently at most 2 log(3/2)+o(1)=0.810930…+o(1) of the gap is attained. Thus at least **18.9% asymptotically** is missed by every one-apex width combined. This bound uses no conjectural collision model; the computed distinct coverage near one half is not being claimed as its limit.

## 1. Remove the large Ferrers terms explicitly

If x has binary digits b_i, the recursion gives
```
J(x)=Σ_i b_i ceil(floor(x/2^(i+1))/2) = x R(x)/N + O(r),
R(x)/N = Σ_i b_i 2^(−i−2).
```
This is uniform in x because each rounding error is bounded. Put u=y/N, g=1−u, w=u/g and X(y)=Nw. For any gap hit x=X(y)+O(1), from the main term N[gx−y] and all other terms O(N). It follows that y≤N/3+O(1), and that
```
f_z(x,y)/N =
  g(x−X(y)) −(1+w)R(x)/N +g R(y)/N −z(w+u)/2 + O(r/N).
```
The error is uniform on the O(1)-wide band in x. One may discard a fixed-width relative neighborhood of y=0 or y=N/3 and recover those limits at the end. Each y,z has at most six hits by the prior monotone-step theorem.

## 2. Equidistribute the fractional root with its low-bit marks

Fix L=2^k, and separately fix x and y modulo L. The two reversal terms can now be replaced by constants to within O(1/L), since discarding all bits from position k up changes R/N by at most 1/(2L). On any fixed subinterval of 0≤u≤1/3, X(y)/L is equidistributed modulo one along each fixed residue y mod L. An elementary proof: write y=b+Lh. For each nonzero integer frequency m, the derivative of mX(b+Lh)/L with respect to h is m/(1−u)^2, monotone and bounded for fixed m, with derivative in u bounded away from zero. Remove O_m(δ N) points lying over small neighborhoods of its finitely many integer crossings. On each remaining interval the successive phase differences stay monotone and a fixed distance from integers. Their exponential sum is O_{m,δ,L}(1): write each term as its difference with the next term times (1−exp(2πi·difference))^(−1), and sum by parts, using bounded total variation of the multiplier. Divide by N, then let δ→0. This proves the needed Weyl criterion; the same argument applies to any smaller u interval.

For a fixed x residue and y residue, the allowed interval for x−X(y) has length (3/4)/g, up to O(1/L)+o(1); its center is shifted by the reversal constants and the singleton mark. A uniform fractional translate of the step-L lattice sees this interval with mean length/L, independent of its shift. To apply this when u varies, partition its range into small intervals and sandwich the moving endpoints by fixed intervals, then let the partition mesh tend to zero. Summing over all x residues cancels the factor L, and summing over y residues produces the usual Riemann integral in u. End neighborhoods cost O(their length times N); then send L→∞ so the reversal truncation error vanishes. Both z choices have the same leading measure. The result is
```
2N integral_0^(1/3) (3/4)/(1−u) du = (3/2)N log(3/2).
```
Distinct attained values are at most this number of triples. Precisely, their limsup fraction is at most 2 log(3/2), so the missing fraction has liminf at least 1−2 log(3/2)=0.189069… .

## 3. Linear-time replay

The old rowwise binary search can be replaced by a single monotone pointer for each z. For odd y=2u+1, the recursion gives ΔJ(y)=ΔJ(u)−ceil(u/2), so induction proves ΔJ(y)≥−(y+1)/2 for every y (even y has nonnegative increment). Also ΔR(y)≤N/4. Thus f_z(x,y+1)−f_z(x,y)≤−N/2: as y increases, the first viable x never goes backward. The pointer advances at most N/2 times per z, and the scan inspects only a bounded number of hits per y. Including the seen array this is O(N) time and space.

| r | distinct attained | parameter triples | longest missing run |
|---:|---:|---:|---:|
| 20 | 393,514 | 638,912 | 17 |
| 21 | 786,484 | 1,275,363 | 17 |
| 22 | 1,572,019 | 2,552,139 | 21 |
| 23 | 3,144,353 | 5,100,698 | 23 |
| 24 | 6,291,755 | 10,206,632 | 22 |

```js
function census(r){
 const N=2**r,M=N/2,L=3*N/2,U=9*N/4,rev=new Int32Array(M),J=new Int32Array(M),seen=new Uint8Array(U-L-1);
 for(let x=1;x<M;x++){let u=x>>1;rev[x]=rev[u]/2+(x&1)*M/2;J[x]=J[u]+(x&1)*Math.ceil(u/2);}
 let total=0;for(let z=0;z<2;z++){let x=0;
  for(let y=0;y<M;y++){
   const f=x=>N*(x-y)-rev[x]+rev[y]-x*y-J[x]-J[y]-z*(Math.ceil(x/2)+Math.ceil(y/2));
   while(x<M&&f(x)<=L)x++;
   if(x===M)break;
   for(let a=x;a<M;a++){let v=f(a);if(v>=U)break;seen[v-L-1]=1;total++}
  }
 }
 let attained=0,gap=0,run=0;for(const a of seen){if(a){attained++;gap=Math.max(gap,run);run=0}else run++}
 return {r,N,attained,total,maxGap:Math.max(gap,run)}
}
for(const r of [20,21,22,23,24]) console.log(census(r));
```

The proof counts the marked Ferrers chart, not different transcripts with the same target value. It excludes a positive asymptotic fraction only within the one-apex model. It is not an exclusion for two-apex tournaments or an unrestricted Chan–Pak theorem.
