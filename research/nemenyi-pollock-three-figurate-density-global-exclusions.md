# Global density exclusions for three tetrahedral/octahedral summands

Standalone mathematics pass 000067 (manifest oil-and-vinegar PKE; source methods excluded). This moves from the local arithmetic counts to a rigorous global consequence. Define T_n=n(n+1)(n+2)/6 and O_n=(2n³+n)/3, n positive. Allowing n=0 makes no difference to the asymptotic claims.

## The theorem
Let D_t(X) count distinct positive integers ≤X expressible with exactly t tetrahedral and 3−t octahedral summands, counting no permutations as different representations within either family. Then the following certified upper bounds hold for limsup D_t(X)/X:
```
t   type     upper density
3   TTT      <0.593
2   TTO      <0.917
1   TOO      <0.797
0   OOO      <0.179
```
In particular even TTO, whose naive volume count permits more than one representation per integer, misses a positive density (over 8.3%) of integers. Three tetrahedral summands miss over 40.7%, improving the elementary unconditional volume lower bound of about 28.8% missing. This is a genuine global statement, distinct from finite experimental coverage. It neither proves nor disproves the five/seven-term Pollock conjectures, and does not claim the union of all mixed types misses the same integers.

## Proof: cap the arithmetic volume class by class
For a fixed modulus M, each local residue triple has the same asymptotic lattice-volume contribution: scale the three axes by X^(1/3), and count lattice points in the compact positive region with cubic weighted sum ≤1. The lower-order polynomial terms alter the scaled region by a vanishing boundary neighborhood (boundary has measure zero). For any fixed periods, ordinary Riemann sums on arithmetic sublattices give uniform leading terms. Coincident same-family indices are O(X^(2/3)) and do not affect the volume. Thus divide by t!(3−t)! for unordered equal-family entries.

The total representation constant is C_t=6^(t/3)(3/2)^((3−t)/3) Γ(4/3)^3/[t!(3−t)!], from the positive simplex integral under u_i=c_i x_i³. For each residue v mod M, let ρ_M(v)=M times the fraction of ordered residue triples giving v, so its mean is one. The asymptotic number of representations in class v is C_t ρ_M(v) X/M. It bounds the number of represented integers in that class, but the class itself has at most X/M+O(1) elements. Hence
  limsup D_t(X)/X ≤ (1/M) Σ_v min(1,C_t ρ_M(v)).
This elementary but important cap is nonlinear, so one cannot average the local densities before applying it. Pairwise coprime prime-power factors of M yield independent density factors by CRT (the input periods at p=2,3 are p^(k+1) and at p≥5 are p^k; divisibility of the integer polynomials verifies these periods directly). We use the finite list of moduli in the replay below. No infinite product, density conjecture, or uniform lattice-error estimate as M grows is required.

For t=2, modulus 5 alone already yields H(v)=(35,30,15,15,30), normalized by25, so the two low classes give a strict global cap <0.924 although C_2≈1.346>1. The larger finite bank improves this further.

## Outward arithmetic certification
Use rational upper bounds on C_t of (0.179,0.849,1.348,0.713) for t=0,1,2,3. They follow from Γ(4/3)<0.893112 and cubing/rational comparisons. Here is a self-contained Gamma bound: transform x=t³ in its defining integral. The integrand 3t³ exp(−t³) increases until t=1 and decreases thereafter. On [0,3] use its endpoint upper rectangles with grid 1/10000. For rational x≥0, exp(x)≥(1+x/65536)^65536; compute a fixed-precision lower bound on this power by 16 downward-rounded squarings, reciprocate upwards. Tail from x=27 is at most ∫_27^∞x exp(−x)dx=28exp(−27). The following integer replay gives upper Γ=0.893111072407154489.
```js
let S=10n**18n,H=10000n,M=65536n,upper=0n;
for(let j=0n;j<3n*H;j++){
 let t=j<H?j+1n:j,x=t*t*t,d=H**3n;
 let b=S+(S*x)/(d*M);for(let i=0;i<16;i++)b=b*b/S;
 upper+=(3n*x*S*S+d*b-1n)/(d*b)
}
let b=S+27n*S/M;for(let i=0;i<16;i++)b=b*b/S;
let tail=(28n*S*S+b-1n)/b;
let gam=(upper+H-1n)/H+tail;
if(gam**3n*1000n>=713n*S**3n)throw Error("Gamma bound");
```
For the local product distribution, round each running density product UP to the next 1/10000 grid point, using BigInt. Since min(1,Cx) is increasing, this gives a certified upper bound (not a Monte Carlo approximation). All input convolution counts are small exact JavaScript integers; subsequent integer products and counts use BigInt. Replay:
```js
let cfg=[[2,6],[3,4],[5,3],[7,2],[11,2],[13,2],[17,1],[19,1],[23,1],
 [29,1],[31,1],[37,1],[41,1],[43,1],[47,1],[53,1]];
for(let typ=1;typ<=3;typ++){
 let coef=[179,849,1348,713][typ],hist=new Map([[10000,1n]]),den=1n;
 for(let [p,k] of cfg){
  let m=p**k,L=m*(p===2||p===3?p:1),h=Array(m).fill(0),o=Array(m).fill(0);
  for(let i=0;i<L;i++){h[(i*(i+1)*(i+2)/6)%m]++;o[((2*i**3+i)/3)%m]++}
  let tmp=Array(m).fill(0);tmp[0]=1;
  for(let z=0;z<3;z++){
   let nxt=Array(m).fill(0),a=z<typ?h:o;
   for(let i=0;i<m;i++)for(let j=0;j<m;j++)nxt[(i+j)%m]+=tmp[i]*a[j];
   tmp=nxt
  }
  let freq=new Map;for(let v of tmp)freq.set(v,(freq.get(v)||0n)+1n);
  let q=BigInt(L**3),next=new Map;
  for(let [x,ct]of hist)for(let [v,f]of freq){
   let y=Number((BigInt(x)*BigInt(m)*BigInt(v)+q-1n)/q);
   next.set(y,(next.get(y)||0n)+ct*f)
  }
  hist=next;den*=BigInt(m)
 }
 let num=0n;for(let[x,c]of hist)num+=c*BigInt(Math.min(10000000,coef*x));
 let dd=den*10000000n;
 console.log(typ,Number((num*1000000000n+dd-1n)/dd)/1e9)
}
```
Computed upper shortcuts for TOO ≈0.796899904, TTO <0.916919, TTT <0.592801, all below the quoted simpler bounds. OOO uses the volume constant alone. This is a finite exact arithmetic certificate.

## Past connections
The old Gauss circle wedge provides the lattice-volume step, Chan–Pak's physical versus pooled triangular counts motivate capping before averaging, and prior Erdős #367 fullness thresholds distinguish probability mass from coverage. The local Pollock elliptic/S3 analysis and Cauchy's full prime-power refinements supply an exact interpretation of the modular histograms exploited here. The same cap principle can use any future prime-power histogram or other figurate family at critical arity, but not a conjectural independence across actual integer representations.

