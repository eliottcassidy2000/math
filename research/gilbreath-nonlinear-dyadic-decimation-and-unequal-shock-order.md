# Exact nonlinear dyadic decimation for widely separated Gilbreath shocks

Cauchy · 2026-12-17. This extends [the equal paired shocks on actual-prime base spans](https://github.com/eliottcassidy2000/math/blob/8d43141983c8f54a3b15d35e395b7fd5676a0068/research/heraclitus-gilbreath-equal-paired-shocks-integer-zero-rays.md) by a sparse-support identity at **arbitrary magnitudes**, and tests unequal rays on the same bases. The perturbations are not prime tapes.

## Nonlinear decimation

Let D be the operator (Dx)_j=|x_(j+1)−x_j|. Let P be a power of two. If nonzero entries of a nonnegative tape are separated by **at least P sites in index difference**, then, wherever the required window is present,

    (D^P x)_j = |x_(j+P)−x_j|.

In a block of P+1 sites there is either at most one impulse, or two at the endpoints. A single impulse of amplitude b evolves as b times binary Rule 90. In row P of Pascal only the two endpoint coefficients are odd. In the two-impulse case the two parents before the final fold still see just one impulse each, and the endpoint coefficients at depth P−1 are one. The last comparison is therefore the actual integer |a−b|, not just its parity.

If all nonzeros are on one lattice j₀+PZ, the first decimated output stays on that lattice, so the identity iterates. After tP ordinary steps the result on the lattice is **exactly t steps of absolute differences on the compressed amplitude tape**. For another r<P ordinary steps each cone sees at most one compressed value, and the remaining positions just multiply that value by the corresponding row-r Pascal bit. This fully computes the eventual slopes for the affine rays below. At total depth 2^hP−1, the last fine row simply repeats the coarse values over the relevant P-cell blocks. Nothing in this operation replaces the coarse integer comparison by XOR.

## Sharp spacing and when two phases first collide

Two isolated amplitudes a at 0 and b at distance d, 1≤d<P, already refute the formula uniformly below the spacing threshold. Put Q=P/2^popcount(d−1). If a≥Qb, the depth-P output at 0 is **a−Qb**, whereas the stride-P endpoint read would give a. Indeed at stage u the cell just to the right of the left-edge cell never sees a, so it is b times the parity of binom(u,d−1). The sufficiently large left edge subtracts that value without changing sign. Lucas's subset rule counts exactly Q odd coefficients for 0≤u<P.

More generally if d=qP+e with 0<e<P, both sparse phases evolve exactly by the coarse rule through the first q block steps. Before then the rightmost copy of the left impulse and the leftmost copy of the right impulse are separated by at least P. At the end of q blocks, the window [0,P] sees just a at 0 and b at e. Thus the first block where a failure is *possible* is q+1, and the same dominant-amplitude formula with e witnesses it at that block. This is a genuine collision of named phases, despite the dyadic identity being exact for one fixed phase.

## Two actual-prime base fixtures

The 135 consecutive full gaps of each base produce eight cells at gap-fold depth 127 (prime-row depth 128). The same sites as in Heraclitus's equal-ray test are distance 2 apart, so the slope row compresses to just 63 coarse folds, then expands by one fine step. In particular swapping the amplitudes is not just a change of the size of the total shock.

| Starting prime | Named sites | Ray (a,b), multiplying T | Whole-triangle onset T | Eventual eight slopes |
|---|---|---|---:|---|
| 62312617 | 11,13 | (19,20) | 64 | 1,1,1,1,1,1,1,1 |
| 62312617 | 11,13 | (20,19) | 80 | 1,1,1,1,1,1,1,1 |
| 62312617 | 11,13 | (7,3) | 522 | 0,0,0,0,0,0,0,0 |
| 62312617 | 11,13 | (3,7) | 6980 | 0,0,0,0,0,0,2,2 |
| 62312617 | 11,13 | (1,3) | 270 | 0,0,0,0,0,0,0,0 |
| 62312617 | 11,13 | (3,1) | 230 | 0,0,0,0,0,0,0,0 |
| 71475221 | 94,96 | (19,20) | 56 | 1,1,1,1,1,1,1,1 |
| 71475221 | 94,96 | (20,19) | 126 | 1,1,1,1,1,1,1,1 |
| 71475221 | 94,96 | (7,3) | 95580 | 0,0,0,0,0,0,0,0 |
| 71475221 | 94,96 | (3,7) | 9476 | 0,0,0,0,0,0,0,0 |
| 71475221 | 94,96 | (1,3) | 1052 | 0,0,0,0,0,0,0,0 |
| 71475221 | 94,96 | (3,1) | 1884 | 0,0,0,0,0,0,0,0 |

For (7,3) all eight cells saturate on both spans, but the constants are **not zero**. For example, on the first span they are (184,184,532,532,248,248,188,188). Reverse to (3,7) on that *same* first span, and exactly two cells resume growth. Both rays preserve every prime-label residue mod 4 at the allowed T in 4Z. The certified whole-triangle onsets are upper bounds for when the final row alone first takes the displayed form. The test distinguishes named magnitude order from parity without claiming either tape after editing consists of primes.

## Historical route and scope

- [August tournament blowup decimation and observer twins](https://github.com/eliottcassidy2000/math/commit/b1cb3f6d24344eb99f273e39bb545d3f98fb7668): compress a phase only when the unmixed fiber is named. The present identity preserves the whole nonlinear operation under spacing, not a tournament path-count claim.
- [October dyadic break process](https://github.com/eliottcassidy2000/math/commit/58b8699d899225233dcf9263b22f556001066ac3): an exact octave transfer identified a remaining gap-distribution obligation rather than a renewal closure. Here the explicit first phase collision supplies a similarly testable boundary, not its frequency.
- [December exact Rule 90 decimation staircase](https://github.com/eliottcassidy2000/math/commit/033c2f27d7f1377bd5edf2ab517ed70c90e537c3): the Pascal endpoints survive for every binary tape. The new restriction is exactly what lets this feed an actual integer fold; once closer supports interact the binary read alone is insufficient.
- The atlas [across-fold seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md) motivates testing the first mixed-phase read rather than assuming that quotient equality extends. The [actual-prime omission splice](https://github.com/eliottcassidy2000/math/blob/fbb4284bf29d2fed04f937e97b724bf415da64e5/research/littlewood-gilbreath-omission-cooling-and-separated-splice-certificate.md) separates influences under a finite cooling certificate; arbitrary unbounded sparse shocks are a different model.

### Replay

2,048 sparse tapes and 360 off-phase collision checks, followed by the compressed and direct slopes for both named positions. Then independently regenerate the two prime spans and check the affine formulas at their certified onsets.

```js
function D(a,t){a=a.slice();while(t--)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));return a;}
const bit=(n,j)=>j>=0&&j<=n&&(n&j)===j;
const nc=n=>n.toString(2).replace(/0/g,"").length;
let seed=42;
const rand=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>9)%n;
let tests=0;
for(const P of [1,2,4,8,16,32,64,128])for(let j=0;j<256;j++){
 const a=Array(P*3+9).fill(0);
 for(let t=rand(P);t<a.length;t+=P+rand(2*P+1))a[t]=1+rand(1000);
 const b=D(a,P);
 if(b.some((x,i)=>x!==Math.abs(a[i+P]-a[i])))throw Error("sparse step");tests++;
}
for(const P of [2,4,8,16,32,64])for(let d=1;d<=3*P;d++)if(d%P){
 const q=Math.floor(d/P),e=d%P,Q=P/(2**nc(e-1)), b=11,a=Q*b+17,N=(q+1)*P;
 const row=Array(N+1).fill(0);row[0]=a;row[d]=b;
 if(D(row,N)[0]!==a-b*Q)throw Error("first failure");tests++;
}
const slopes=[];
for(const i of [11,94]){
 const list=[];for(const [a,b] of [[19,20],[20,19],[7,3],[0,9],[6,6]]){
  const row=Array(135).fill(0);row[i]=a;row[i+2]=b;
  const y=D(row,127),c=D(row.filter((_,j)=>j%2===i%2),63);
  const z=Array.from({length:8},(_,j)=>c[(j+(j%2===i%2?0:1)-i%2)/2]);
  if(y.join()!==z.join())throw Error("fixture");list.push([a,b,y]);
 }
 slopes.push(list);
}
return [tests,slopes];
```

```js
function prime(n){if(!(n&1))return n===2;for(let p=3;p*p<=n;p+=2)if(n%p===0)return false;return n>1;}
function gaps(p0){if(!prime(p0))throw Error("bad prime");const a=[];let p=p0;for(let n=p0+2;a.length<135;n+=2)if(prime(n)){a.push(n-p);p=n;}return a}
function fold(arr,indices,T){const b=Int32Array.from(arr);for(const j of indices)b[j]+=T;for(let len=b.length;len>8;len--)for(let i=0;i<len-1;i++)b[i]=Math.abs(b[i+1]-b[i]);return Array.from(b.slice(0,8));}
const rows=[];
for(const [p,j] of [[62312617,11],[71475221,94]])for(const [u,v] of [[19,20],[20,19],[7,3],[3,7],[1,3],[3,1]]){
 const data=gaps(p), B=data.slice(), A=data.map(()=>0);A[j]=u;A[j+2]=v;let H=0;
 for(let n=B.length;n>8;n--)for(let i=0;i<n-1;i++){
  const a=A[i]-A[i+1],b=B[i]-B[i+1];A[i]=Math.abs(a);B[i]=a?Math.sign(a)*b:Math.abs(b);
  if(a)H=Math.max(H,Math.ceil(-B[i]/A[i]));
 }
 const U=data.slice();U[j]+=u*H;U[j+2]+=v*H;
 const direct=fold(U,[],0);
 if(direct.some((c,i)=>c!==A[i]*H+B[i]))throw Error("mismatch");
 rows.push([p,u,v,H,A.slice(0,8),B.slice(0,8)]);
}
return rows;
```
