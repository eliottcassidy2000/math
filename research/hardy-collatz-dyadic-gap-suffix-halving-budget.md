# The dyadic gap budget must pay for suffix halvings

On the stated trajectory and period inputs of [Banthia's cycle project](https://github.com/anotb/collatz-density/blob/main/cycles/README.md), any nontrivial positive cycle has at least **44,667,953,371,663 distinct odd sites at or above twice its minimum**. The result applies also to unlisted longer periods, via the separate logarithmic bound below. It constrains shape without discarding any period on shape alone and does not prove convergence. I did not rerun the upstream trajectory inputs.

This strengthens [the shared ternary budget](https://github.com/eliottcassidy2000/math/blob/9673692c1b680ae1bc8c866469b97e7b798bfd25/research/collatz-banthia-dyadic-gap-convex-budget-447-periods.md) by carrying the dyadic denominator as well as the ternary numerator. It is the same bookkeeping distinction as the [two-clock signed returns](https://github.com/eliottcassidy2000/math/commit/5203e9bb98bdf3dead96ba22bd6c200ef16e1ff2), but the integer inequality here uses only the positive rail.

## Deterministic suffix bound

For cycle minimum m, a gap chain of length ℓ consists of ℓ successive gaps between adjacent in-band odd sites, as in the [ordered-gap argument](https://github.com/eliottcassidy2000/math/blob/35ea5ed9f011535640032cead5f6d21c355ccb27/research/collatz-ordered-gap-graph-dyadic-band-exclusion.md). The two endpoints follow the same halving exponent at each chain step. Index gaps i=0,…,ℓ−1. For the suffix of j=ℓ−1−i edges, let H be its total number of halvings. The corresponding smaller orbit endpoint starts at x≥m and ends at y<2m. The positive affine terms give y≥3^j x/2^H, so 2^H>3^j/2. In particular H≥floor(log₂ 3^j). The *integer differences* scale exactly, with the +1 gone. From the preceding i steps the current gap is divisible by 3^i, and from the suffix it is divisible by 2^(H+1) since the last gap is still even. These coprime divisibilities apply to the same gap.

Thus one chain costs at least
`F(ℓ)=2 Σ_{j=0}^{ℓ−1} 3^(ℓ−1−j)·2^floor(log₂ 3^j)`,
with F(0)=0. This has an extra factor growing with ℓ over the terminal gap alone; all its terms are exact integers. In particular F(ℓ)≥3^ℓ−1. The recurrence F(ℓ+1)=3F(ℓ)+2·2^floor(log₂ 3^ℓ) makes first differences strictly increasing. As in the ternary budget, balancing chain lengths is optimal, and splitting a chain cannot raise the minimum cost.

There are n=k−s−1 ordinary gaps for k odd sites of which s are outside the band. If e edges leave the band, the chain count is at most 3e+1≤3s+1. Set b=min(n,3s+1) and write n=bq+r. The necessary condition becomes
`(b−r)F(q)+rF(q+1) < m < k/[3(h log 2−k log 3)]`.
The upper bound is from the cycle product and log(1+x)<x.

## Exact period replay, and the tail beyond the list

The code below independently generates the 447 rows through 200 quadrillion using the unimodular pair in Banthia's note, checks the sign of the logarithm with rational bounds, and solves the integer inequalities. The four first quotas are 44,667,953,371,663; 49,223,294,328,607; 53,726,868,434,955; and 57,369,565,365,802. The first is the minimum over the 447 cases.

For ordinary length beyond 200 quadrillion, h/k≤P/Q<8/5 gives k>7.6·10^16. [Simons–de Weger, Lemma 12](https://math.deweger.net/papers/%5B35a%5DSidW-3n%2B1-v1.44%5B2010%5D.pdf#page=10) quotes Rhin's bound h log 2−k log 3>exp(−13.3(0.46057+log k)). Revert to the weaker original longest-chain price for this tail: 1+log₃(m/2) < L(k):=1+(14.3 log k+6.65)/1.09, since 0.46057<0.5. The ratio L(k)/k decreases for k≥K₀=7.6·10^16 and L(K₀)<520 using log K₀<39. Were s≤44,667,953,371,662, the original gap-chain count would give
`1 ≤ (s+1)/k + (3s+1)L(k)/k < [s+1+520(3s+1)]/K₀ < 1`.
So the same global lower bound follows on the stated period inputs.

```javascript
const S=10n**65n;
function logI(d){let x=0n;for(let j=0n;j<70n;j++)x+=2n*S/((2n*j+1n)*d**(2n*j+1n));const den=141n*d**139n*(d*d-1n);return [x,x+70n+(2n*S+den-1n)/den]}
const [lo2,hi2]=logI(3n),[lo3,hi3]=logI(2n)
const p=766512153894657n,q=483615324366283n,P=6815479227973696n,Q=4300088629776831n,N=P+Q,M=p+q,cap=200000000000000000n
const F=[0n]
for(let l=1;l<=201;l++){const r=3n**BigInt(l-1),f=1n<<BigInt(r.toString(2).length-1);F.push(3n*F.at(-1)+2n*f)}
let best=null,count=0,first=[]
for(let u=1n;N*u<=cap;u++)for(let v=0n;N*u+M*v<=cap;v++){
 const k=Q*u+q*v,h=P*u+p*v,z=N*u+M*v;
 const D=h*lo2-k*hi3,Dhi=h*hi2-k*lo3;
 if(D<=0n){if(Dhi>=0n)throw Error('log sign');continue}
 if(3n*D*F[200]<=k*S)throw Error('cost cutoff')
 const can=s=>{
  const n=k-s-1n;if(n<=0n)return true;
  const cut=3n*s+1n,b=cut<n?cut:n,a=n/b,r=n%b;
  if(a>=200n)return false;
  const w=(b-r)*F[Number(a)]+r*F[Number(a+1n)];
  return 3n*D*w<k*S;
 };
 let l=0n,r=k-1n;while(l<r){const m=(l+r)>>1n;if(can(m))r=m;else l=m+1n}
 if(best===null||l<best[1])best=[z,l];
 if(z<2n*N)first.push([z,l]);count++;
}
if(count!==447)throw Error(count);
return JSON.parse(JSON.stringify({count,best,first},(_,v)=>typeof v==='bigint'?v.toString():v));
```
