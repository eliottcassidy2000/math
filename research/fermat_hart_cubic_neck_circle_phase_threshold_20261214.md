# At the cubic Hart neck the required multiplier has discrete phase tiers

[Gauss’s first parity line at fixed near-rational ratios](https://github.com/eliottcassidy2000/math/blob/f9a06cdfb51dc860e4ed5b8454f7580cf2416d33/research/gilbreath_hart_rational_neck_exact_first_multiplier_20261214.md) and [Riemann’s exact first jump](https://github.com/eliottcassidy2000/math/blob/35fa0bd93e38ad0e5e085aa8ea87a286ee1fff53/research/gilbreath_hart_near_diagonal_exact_multiplier_transition_20261214.md) hold when the allowed interval on that line contains an integer automatically. This note extends the first-line calculation to growing midpoint budgets and locates the next transition, where the interval has bounded width and can miss the integers. It gives a genuine clock on factor ratios inside the [worst-case multiplier tradeoff](https://github.com/eliottcassidy2000/math/blob/7fa4ced9990f540d2dd649b3d44b5e2dbd32feef/research/gilbreath_balanced_semiprime_worst_case_multiplier_square_root_barrier.md#sharp-tradeoff-with-a-growing-midpoint-allowance).

Let q<r be odd primes, Δ=r−q, n=qr. Let L≥1 be the integer number of consecutive allowed midpoint probes for each multiplier, starting at ceil(sqrt(kn)); M_L is the least proper-gcd multiplier. Assume q→∞ and L=o(q). We focus on Δ=o(q).

**Exact first jump.** Multiplier 1 works iff Δ<2L+sqrt(8Lq), by comparing the integral center (q+r)/2 to sqrt(qr). Once this inequality fails, no equal-scale split u=v works at any smaller multiplier than the ones constructed below.

**Wider first-line region.** If Δ≥2L+sqrt(8Lq) and Δ=o((Lq²)^(1/3)), the first winning split is u=v+2. It satisfies

    M_L = 4q²/Δ² − 16 sqrt(L) q²/Δ^(5/2) + O(q/Δ).

Here L can grow, and q, r need not come from a fixed congruence class. The rule for the exact integer v is the first point strictly between the two roots below.

**Cubic neck.** Let Δ/(Lq²)^(1/3)→c>0 and let θ be a limiting phase of 2q/Δ modulo 1. Away from equality boundaries, define

    j* = min { j≥1 : ||j θ|| < 4 sqrt(j) / c^(3/2) }.

Then the first winning split is u=v+2j* for all sufficiently large inputs in this sequence, and

    M_L Δ²/q² → 4(j*)².

It is enough to avoid equality for j through any integer with 4 sqrt(j)/c^(3/2)>1/2, since that line works for every phase. For c<4 the first line always works; at c=5 it can either work (phase near 0) or fail in favor of the second line (phase near 1/2). The phase limit statement does not assert infinite prime-pair realizations of every prescribed phase.

## Exact quadratic rail test

For the relevant k<q, the two factors of kn in a proper-gcd square split uniquely as uq and vr with k=uv, up to choosing which is larger. Since q and r are odd the factors have the same parity iff d=u−v is even. The midpoint is a=v(q+r)/2+dq/2. For the large midpoints considered here, the exact condition a−sqrt(kn)<L is

    (dq−vΔ)² < 4L[(q+r)v+dq−L].

For each fixed d this is a strict quadratic inequality in the integer v. Its interval has center and squared half-width

    c_d = dq/Δ + 2L(q+r)/Δ²,
    w_d² = [4L((q+r)dq/Δ +dq−L)]/Δ² + [2L(q+r)/Δ²]².

Indeed write v=dq/Δ+s and complete the square. The smallest v admitted on a line is floor(c_d−w_d)+1 if this is below c_d+w_d and positive. This proves the exact test without any rounding convention at the strict boundary.

In the wider first-line region, for d=2 the half-width tends to infinity, and the lower boundary is 2q/Δ−4sqrt(L)q/Δ^(3/2)+O(1). To see the error, the center shift and Lq/Δ² are bounded by the lower assumption on Δ. The relative correction Δ/q in the width gives an additive O(sqrt(L/Δ)) term, also bounded. Substitution into v(v+2) gives the stated expansion; the square of the width is O(q/Δ).

At the neck, c_d−dq/Δ=o(1) and w_d→sqrt(8d)/c^(3/2) for fixed positive d, yielding the phase criterion. In both regions a working fixed positive line gives k=O((q/Δ)²) and k<q: below the neck, for the first line 4q²/Δ²≤q/(2L) by the lower bound on Δ. In the neck k=o(q). Any competing smaller k has v=O(q/Δ) because vr≤2(sqrt(kn)+L); thus the exact inequality gives |dq−vΔ|=o(q), since Δ≫L. Hence d is bounded and positive unless d=0, already excluded. For each possible positive line, k=(d²+o(1))q²/Δ², so the least feasible d gives the least multiplier. Also v,u=O(q/Δ) are both less than q,r in the constructions, so the gcd is proper.

## Literal prime examples

At L=1 two adjacent examples in the c≈5 band have visibly different costs:
     
| q | r | phase | d | first multiplier |
|---:|---:|---:|---:|---:|
| 1,000,003 | 1,049,891 | 0.0899214… | 2 | 1,680 |
| 1,023,299 | 1,073,869 | 0.4705952… | 4 | 6,885 |

The replay enumerates all earlier multipliers with exact BigInt square roots and proper gcds. These are arithmetic examples, not claims of fold selection or of a way to find the factors from the phase alone.

```js
const N=1200000,S=new Uint8Array(N);for(let i=2;i*i<N;i++)if(!S[i])for(let j=i*i;j<N;j+=i)S[j]=1;
function root(x){let U=1n<<BigInt(Math.ceil(x.toString(2).length/2)),v=(U+x/U)>>1n;while(v<U){U=v;v=(U+x/U)>>1n;}return U;}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function first(q,r,L){const n=BigInt(q)*BigInt(r);
 for(let k=1;k<=10000;k++){const f=BigInt(k)*n;let a=root(f);if(a*a<f)a++;
  for(let j=0;j<L;j++){const m=a+BigInt(j),w=m*m-f,b=root(w||1n);if((w===0n||b*b===w)){const u=gcd(m+(w===0n?0n:b),n);if(u>1n&&u<n)return [k,Number(u)];}}
 }}
function rails(q,r,L){
 const D=r-q;
 for(let j=1;j<=20;j++){const d=2*j,v0=d*q/D;
  for(let v=Math.max(1,Math.floor(v0)-6);v<=Math.floor(v0)+6;v++){
   const a=v*(r+q)/2+d*q/2;
   if((d*q-v*D)**2<8*L*a-4*L*L)return [d,v,v*(v+d)];
  }
 }
}
let got={};
for(let q=1000003;q<1050000&&Object.keys(got).length<2;q+=2)if(!S[q]){
 for(let D=2*Math.floor(4.98*q**(2/3)/2);D<5.02*q**(2/3);D+=2){
  const r=q+D;if(S[r])continue;const z=rails(q,r,1),t=(2*q/D)%1;
  if((z[0]===2&&t<.1)||(z[0]===4&&t>.47&&t<.53)){
    if(!got[z[0]])got[z[0]]={q,r,D,theta:t,c:D/q**(2/3),rail:z,literal:first(q,r,1)};
  }
 }
}
console.log(got);
```
