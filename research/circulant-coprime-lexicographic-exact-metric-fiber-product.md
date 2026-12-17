# Exact metric fibers of ordered CRT tournament products

The [mixed-prime parity mask](https://github.com/eliottcassidy2000/math/blob/2304e93ba5c855c90909514783450a1ae24f28d0/research/circulant-mixed-prime-parity-zeta-mask-and-45-63-census.md) tests general cyclic charts at crossed primes. Here is a closed family where the **whole** metric fiber factors, not just a known list of reversals. It extends the [central-coset packet product](https://github.com/eliottcassidy2000/math/blob/aeccca141ecda3b2874dc81aa0ef8b3f65c5dccf/research/circulant-tournament-packet-block-concatenation-hidden-fibers.md) to coprime blocks, including blocks with nontrivial internal interleaved fibers.

Let N=m_1⋯m_r, where the m_i>1 are odd and pairwise coprime. Use CRT to view a difference as x=(x_1,…,x_r). Pick any local cyclic tournament sign f_j on Z/m_j. Define a(x) by f_j(x_j) at the first nonzero coordinate j, and a(0)=0. This is the labelled cyclic lexicographic product with the displayed order of priority.

**Exact result.** The entire labelled cyclic simplex-metric fiber at a consists of the lexicographic products in that *same order* in which each f_j is replaced independently by an element of its local labelled cyclic simplex-metric fiber. There is no extra non-lexicographic chart in this fiber.

## The comparison at three points forces product form

Decompose the degree-j contribution as δ_0(x_1)…δ_0(x_(j−1)) f_j(x_j), constant in later coordinates. Since f_j is odd, its constant Fourier mode vanishes. The summand belongs precisely to the bands whose last nonzero Fourier coordinate is j. Any algebraic packet sign choice preserving the metric acts separately on these bands by multiplication by ±1, as in the [Galois packet dictionary](https://github.com/eliottcassidy2000/math/blob/4d4698222610e6ce35fce7481c81f806a3ac7833/research/circulant-tournament-simplex-metric-rigidity-prime-and-prime-square.md).

Let g be a candidate that is still a sign chart, and call its transformed band j contribution g_j. Each g_j is odd in its last coordinate and constant in later ones. Indeed, negating the local character at j preserves its local order and by coprimality also preserves the total conductor. With a fixed earlier prefix y≠0, evaluate g at (y,0,0,…), (y,t,0,…), (y,−t,0,…). They are respectively u,u+v,u−v with u=±1 and v=g_j(y,t). All three are ±1, forcing v=0. Thus every transformed band still vanishes on nonzero prefixes. At prefix zero, g_j(0,t) is an odd local sign word. For each local character, grouping its full Fourier coefficients over the earlier coordinates, the unchanged prefix delta forces the same sign choice at every compatible earlier character frequency. Equivalently, equality of the packet squares restricted to the band gives equality of the local Fourier squares. Thus g_j(0,⋅) lies in the local metric fiber. Conversely any such independent local changes preserve the global Fourier squares on their disjoint bands, and their product is still a tournament.

There is a direct geometric read of the local autocorrelations as well. Shifted different bands are orthogonal, so the global autocorrelation at x is
```
Σ_j 1_(x_1=…=x_(j−1)=0) · A_(f_j)(x_j) · product_(i>j) m_i.
```
On a nonzero displacement supported only in coordinate j, the deeper terms vanish and the earlier terms are known constants. One can therefore recover every local autocorrelation from the global simplex metric.

## Counts and the cycle comparison

Different orders of the same CRT factors cannot share a labelled chart of this form: the axes fix the local signs, and on two coordinates one can choose opposite local signs to decide which priority comes first. Thus when N has r distinct prime factors p_i, the priority family contains exactly
```
r! · 2^(sum_i (p_i−1)/2 − r)
```
different labelled metric fibers, each with exactly 2^r charts. In particular order 105 has **192** such eight-chart fibers. For factors 9 and 5 there are exactly four lexicographic eight-chart fibers; for factors 9 and 7 there are eight. These are proper subfamilies of the known [mixed-prime global censuses](https://github.com/eliottcassidy2000/math/blob/2304e93ba5c855c90909514783450a1ae24f28d0/research/circulant-mixed-prime-parity-zeta-mask-and-45-63-census.md), not maximum claims for arbitrary N.

At squarefree order, every local ambiguity is just converse. As with [Euler's consecutive-block proof](https://github.com/eliottcassidy2000/math/blob/9f0b2669ec121ded57bf2e77cc6dd4ccc772f732/research/circulant-packet-metric-fiber-hamiltonian-run-bijection.md), homogeneous outside contacts give a run-reversal bijection: reversing a lower common module reverses its maximal runs; reversing the top quotient reverses the order of the runs and keeps their interiors. For a cycle contained in one module, use its own internal bijection. Apply recursively. Hence all those 192 eight-chart fibers at 105 hide their choices from Hamiltonian-path counts and from every simple-cycle length. For composite local factors no such histogram claim is made unless the local changes have a suitable run bijection.

The small exact replay checks all Fourier sign choices at the listed sample products.
```js
function mob(x){let r=1;for(let p=2;p*p<=x;p++)if(x%p===0){x/=p;r=-r;if(x%p===0)return 0;}return x>1?-r:r;}
function examples(ms){
 const n=ms.reduce((a,b)=>a*b), ds=Array.from({length:n},(_,i)=>i+1).filter(d=>n%d===0);
 function phase(x,m){
   if(!x)return 0;
   if(m===9){const a=x%3||x/3;return a===1?1:-1;}
   return x<=m/2?1:-1;
 }
 const a=Array.from({length:n},(_,x)=>{for(const m of ms){let r=phase(x%m,m);if(r)return r;}return 0;});
 const E=ds.map(d=>{const y=Array(d).fill(0);a.forEach((v,i)=>y[i%d]+=d*v);return y;});
 const F=ds.slice(1).map(d=>a.map((_,i)=>ds.reduce((s,u,j)=>d%u?s:s+mob(d/u)*E[j][i%u],0)));
 let k=0;for(let S=0;S<1<<F.length;S++){
  if(a.every((v,i)=>Math.abs(n*v-2*F.reduce((s,w,j)=>s+(S>>j&1?w[i]:0),0))===n*Math.abs(v)))k++;
 }
 return k;
}
if([examples([3,5]),examples([9,5]),examples([5,9]),examples([9,7]),examples([3,5,7])].join()!=="4,8,8,8,8")throw Error("lexicographic fibers");
```

Archive draws: [odd-cell compatible chart certificates](https://github.com/eliottcassidy2000/math/commit/0429c7d8fdf35fa851468c14bed53e705ba372a3), [Pell height rails with named cores](https://github.com/eliottcassidy2000/math/commit/a0ef4b30bb90535290a715707829c03c74ba6597), and [Zeckendorf-legal dual addresses](https://github.com/eliottcassidy2000/math/commit/2dcc4f03ef12925ee94aa52a821065811d5bf52e).
