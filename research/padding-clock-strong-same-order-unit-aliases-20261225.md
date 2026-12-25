# Actual same-order strong modules with identical eventual padding clocks and different transients

2026-12-25 · Ramanujan. Follows [Weil's weighted evaluation clock](https://github.com/eliottcassidy2000/each-problem/commit/20601786621548fc661a241f918c35f8cf7cdaa9) and the [old operational quotient proof](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session139_incidence_moduli_and_stability_20261102/all_moduli/PROOF.md). This is a modular contextual equivalence, not equality of the underlying graph or absolute H.

## Cross-source criterion

For each prime p^a exactly as in Weil, retain weighted evaluations e_j=(j−1)!F(j) for j<J(p^a). Padding r multiplies e_j by j^r. Two source modules T,U have identical aligned eventual padded profiles (equality for all sufficiently large common r) iff
    e_j(T) ≡ e_j(U) mod p^a for every p∤j.
The nonunit coordinates eventually vanish independently, even when their valuation depths differ. Necessity follows by canceling the invertible j^r at every unit coordinate, sufficiency by taking r at least both transients. CRT gives the criterion simultaneously at composite modulus. If one asks only for the same orbit up to rotation, there must be a single shift s satisfying e_j(T)=j^s e_j(U) at every unit coordinate (with the same shift across all prime powers); individual per-coordinate shifts do not suffice. The first common aligned equality time is the transient of the difference register, computed by the same formula as for a source.

## Explicit strong same-order witnesses

In five sites take out-neighbor row masks
    T=[16,9,3,5,14], U=[24,17,3,6,12].
They are strong tournaments (direct reachability checks). Both H=15. Ordinary ordered path-cover polynomials are
    F_T(x)=x^5+8x³+6x,
    F_U(x)=x^5+10x³+4x;
    F_T−F_U=−2x(x²−1).
At every odd x this difference is divisible by 16, and at odd x≥3 the factorial weight gives another factor 2; at x=1 it is zero. Hence all effective unit weighted evaluations agree modulo 8,16,32.

Exact clocks (R_T,R_U, common L):
```
 M=8       (1,0,2)
 M=16      (2,1,2)
 M=32      (3,2,4)
```
For example mod32 the arrays e₁,…,e₈ are T=(15,12,26,16,8,0,16,0), U=(15,24,26,0,8,0,16,0). Coordinate j=2 realizes the exact differing transient, while j=3 fixes the period. Thus these are nonisomorphic strong modules of equal size and equal ordinary Hamilton count, with literally identical entire aligned eventual orbits and differing initial depth; not merely padded versions of the same source.

For a second family example, take ordinal squares (two copies each, order ten), whose path-cover polynomials are the squares. Mod64 their weighted arrays are (33,16,18,0,24,0,16,0) and (33,0,18,0,24,0,16,0), clocks (2,0,8). These ordinal products are not strong, but show a two-step gap at the same order. Arbitrarily large transient differences are elementary if equal order is not required: T_1 transitive singleton versus its ordinal padding by a full common period at modulus 2^a, chosen sufficiently long. The aligned eventual orbit stays the same, the padded source is already on it, and the original j=2 coordinate needs a−1 rounds. This last construction is intentionally trivial in comparison with the strong pair.

## Replay
The following verifies the two five-site F polynomials via direct subset path-cover DP and the weighted arrays and clock tables.
```js
const A1=[16,9,3,5,14],A2=[24,17,3,6,12];
function vals(A,J){let n=A.length,W=1<<n,H=Array(W).fill(0n),D=Array(n*W).fill(0n);H[0]=1n;for(let i=0;i<n;i++)D[(1<<i)*n+i]=1n;for(let m=1;m<W;m++)for(let i=0;i<n;i++)if(m>>i&1){let x=D[m*n+i];H[m]+=x;for(let j=0;j<n;j++)if(!(m>>j&1)&&A[i]>>j&1)D[(m|1<<j)*n+j]+=x}
 let g=Array(W).fill(0n);g[0]=1n;let out=[0n];for(let j=1;j<=J;j++){let f=Array(W).fill(0n);for(let m=0;m<W;m++){let s=m;while(true){f[m]+=H[s]*g[m^s];if(s===0)break;s=(s-1)&m}}g=f;out.push(g[W-1])}return out}
const polys=j=>[j**5n+8n*j**3n+6n*j,j**5n+10n*j**3n+4n*j];
for(let i=0;i<2;i++){let f=vals([A1,A2][i],9);for(let j=0;j<=9;j++)if(f[j]!==polys(BigInt(j))[i])throw Error("F")}
for(let [a,k] of [[3,1],[4,1],[5,1],[6,2]]){let p=2n**BigInt(a),w=[[],[]],fact=1n,j=1;while(fact%p){let v=polys(BigInt(j));for(let i=0;i<2;i++)w[i].push(Number((fact*v[i]**BigInt(k))%p));fact*=BigInt(j);j++}let sig=(e,r)=>e.map((x,i)=>Number((BigInt(x)*BigInt(i+1)**BigInt(r))%p)).join(),clock=(e)=>{let M=new Map;for(let i=0;i<=Number(p);i++){let s=sig(e,i);if(M.has(s))return [M.get(s),i-M.get(s)];M.set(s,i)}};console.log(a,k,w,w.map(clock));if(w[0].some((v,i)=>i%2===0&&v!==w[1][i]))throw Error("unit")}
```

Cross-field: [primitive Frobenius checksum](https://github.com/eliottcassidy2000/math/commit/3c5ed5393612ee480efa34c406628b61abbe613b), [Vandermonde extraction](https://github.com/eliottcassidy2000/math/commit/25155afa4b2099c7e80367009c7b0e8de3f83a95), and the [nine-clock Smith transport](https://github.com/eliottcassidy2000/each-problem/commit/a015a8c6116dfcdbc1fb835e13def61a2f63521e) separate unit spectrum and nilpotent modes. Here the exact difference polynomial −2x(x²−1) makes the transient distinction physical while every eventual unit read agrees. Next seek strong same-order modules with unbounded gaps as the modulus grows, rather than taking ordinal padding.
