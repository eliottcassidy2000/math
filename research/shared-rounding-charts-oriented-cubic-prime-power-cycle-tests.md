# Oriented pair moments and prime-power cycle tests for a shared rounding chart

**Scope.** In the uniform shared-input centered-floor model, the covariance and one cubic on each named pair recover its oriented phase exactly, for arbitrary positive integer widths (no nesting). A sparse bank admits a common chart precisely when its signed sums vanish on prime-power cycle bases and on the base circle. There is an exact count of remaining aliases, a spanning-tree criterion, and an example where every pair is indispensable. This is an exact reconstruction and falsification test **if** arithmetic gives these reports in the shared-input model. It does not extract a chart from the Lean prime comparisons.

For widths (w_i) and effective origins (α_i), put (e_i(t)=w_i({(t-α_i)/w_i}-1/2)); average over a common period. For nearest-grid rounding use the origin of its jump, not its center. Let (g=gcd(w_i,w_j)), (z={(α_i-α_j)/g}). Then

    E[e_i e_j]     = (g²/2) B₂(z),
    E[e_i e_j²]    = (g³/3) B₃(z),
    E[e_i² e_j]    = −(g³/3) B₃(z).

Use (B_2(z)=z^2-z+1/6) and (B_3(z)=z(z-1/2)(z-1)). Covariance gives exactly the pair ({z,1-z}); the cubic selects the side unless it is 0 or 1/2, where no bit is needed. Notice the cancellation (E[e_i e_j(e_i+e_j)]=0): symmetrizing the cube erases precisely the oriented bit.

**Fourier proof.** The nonconstant coefficients of a centered sawtooth of width w are (iw/(2π k)); those of its square are (w^2/(2π^2 k^2)). The phase is attached to the jump. Only opposite physical frequencies contribute, with indices (k=w_i n/g), (ℓ=-w_j n/g). This cancels the separate widths, leaving (g^2) and (g^3). Sum the coefficients by the [DLMF Bernoulli series](https://dlmf.nist.gov/24.8.E3); the odd polynomial changes sign when (α_i-α_j) changes sign. The relevant cross-series converge absolutely after pairing (or use the (L^2) inner product). This extends the [nested model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f7bdafcef6c316397289a86b7b9f49174f977bea/sources/project-zeros-nested-gram-phase-tomography-and-quartic-seam.md) and the named two-row cubic.

## Exact gluing on a selected graph

Require first that each edge's reports lie on its Bernoulli curve and decode to (r_{ij}) in (mathbb R/gcd(w_i,w_j)mathbb Z), with reverse value negative. Make a graph G with these edges. Let G_q be its induced subgraph on widths divisible by q. A chart exists iff the two tests hold:

1. All oriented cycle sums in G vanish mod 1.
2. For every prime power (q=p^k) occurring in the widths, all oriented cycle sums in G_q vanish mod q.

One may use a fundamental cycle basis at every level by choosing spanning forests. Necessity is telescoping. For sufficiency, integrate residues mod 1 along each component, choose real representatives (u_i), and subtract (u_i-u_j) from each edge; the adjusted labels are integers modulo the edge gcd. At a prime p, solve potentials digit by digit. Given potentials through (p^{k-1}), subtract their edge differences from the labels on G_q and divide by (p^{k-1}). The resulting mod-p labels have zero cycle sums because the original mod-q labels did and the potential differences telescope. Integrate on each component. Then CRT combines the solved digits at the vertices.

In particular on the **complete** comparison graph all these layers are cliques: triangle closure modulo (gcd(w_i,w_j,w_k)) on every triple tests exact realizability. This is not the [toleranced unknown-origin circle](https://github.com/eliottcassidy2000/absolute-shtuka/blob/99562cd6a7bc375d323b53261f30c9fea08baff3/sources/project-zeros-shared-phase-sharp-local-test-budget.md); there the arcs, not edge differences, are the observations. Sparse graphs can require arbitrarily long cycles: use equal widths and a chordless cycle with one nonzero label.

## Exact ambiguity and the cost of a tree

For connected G and consistent reports, the number of charts modulo joint translation is

    product over nonempty levels p^k of p^(c(G_{p^k})−1).

Indeed two solutions differ by a common fractional translation mod 1. After subtracting it, the shifts are integral, considered modulo their respective widths. At digit k their values may be chosen independently on each component of G_{p^k}; equalities at lower digits have already been imposed. Divide by the diagonal integral translation group of order lcm(w_i), removing one p per nonempty level. For disconnected G there is already a continuous relative-shift freedom. Thus full reconstruction is equivalent to connectivity at every level, including level 1.

A single tree can do the job iff a maximum spanning tree with edge weight log gcd reaches (sum_{p^k} (|V_{p^k}|-1)log p) (omit empty levels). Its induced subgraphs are forests, and this bound just sums their edge caps. Equality holds iff each forest connects its level. For (6,10,15), the three pairs alone carry 2, 3 and 5 respectively. Any spanning tree loses a prime’s entire phase residue: there are exactly 2, 3 or 5 possible charts depending on the missing edge. More generally, put a distinct prime on each edge of any connected desired graph and take each width as the product of the incident primes. Every one of those edges is mandatory, even on a complete list of possible reads. For a complete desired graph the quadratic worst case is sharp.

## Inherited proof ideas

- [Zsigmondy prime-power return clocks](https://github.com/eliottcassidy2000/math/commit/c56400831a61f1c0b3bd98d9996842f88302f24b): recover using individual marked prime-power witnesses before combining.
- [Bott/Fermat integral comparison](https://github.com/eliottcassidy2000/math/commit/8ee13e71f68aed5d2cf78c50dd4e42897061bfed): retain the marked orientation that a real comparison forgets. Here symmetrizing the cubic literally kills it.
- [Colored Collatz tables](https://github.com/eliottcassidy2000/math/commit/5a93e35de4be867edc9eb3693e5dd9a173c6d1b1): compare branches only on their actual common modulus, not on a visual overlap.
- [Nonmaximal-order transport](https://github.com/eliottcassidy2000/abstract-structures/commit/ee259961d07d4df905023753061e7199a5d85490): distributive integer CRT does not imply a comparable result for arbitrary ideal charts. In particular none of the statements here imply an arithmetic origin distribution.

## Exact replay

Tests the two moment identities by integrating unit intervals with integer coefficients, and the chart count by exhaustive enumeration. Expected: 8,281 pair moments (both identities per case) and 480 connected bank counts.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a, mod=(a,b)=>((a%b)+b)%b;
let pair=0, bank=0;
for(let a=1;a<=13;a++)for(let b=1;b<=13;b++){
 const g=gcd(a,b),L=a*b/g;
 for(let x=0;x<a;x++)for(let y=0;y<b;y++){
  let Q=0,C=0;
  for(let t=0;t<L;t++){
   const A=2*mod(t-x,a)-a,B=2*mod(t-y,b)-b;
   Q+=4+3*(A+B)+3*A*B;
   C+=3*A*B*B+6*A*B+3*B*B+4*A+8*B+6;
  }
  const d=mod(x-y,g);
  if(Q!==L*(6*d*d-6*d*g+g*g)||C!==L*(8*d*d*d-12*d*d*g+4*d*g*g))throw Error([a,b,x,y,Q,C]);
  pair++;
 }
}
const components=(w,E,h)=>{
 const a=w.map((_,i)=>i),find=i=>i===a[i]?i:find(a[i]);
 for(const [i,j] of E)if(w[i]%h===0&&w[j]%h===0)a[find(i)]=find(j);
 return new Set(w.flatMap((v,i)=>v%h===0?[find(i)]:[])).size;
};
for(let a=1;a<=8;a++)for(let b=a;b<=8;b++)for(let c=b;c<=8;c++){
 const w=[a,b,c],L=w.reduce((x,y)=>x*y/gcd(x,y),1);
 for(let mask=0;mask<8;mask++){
  const E=[[0,1],[0,2],[1,2]].filter((_,i)=>mask>>i&1);
  if(components(w,E,1)!==1)continue;
  let num=1;for(const p of [2,3,5,7])for(let q=p;q<=c;q*=p){
   const k=components(w,E,q);if(k)num*=p**(k-1);
  }
  let good=0;
  for(let i=0;i<a;i++)for(let j=0;j<b;j++)for(let k=0;k<c;k++){
   const r=[i,j,k];
   if(E.every(([u,v])=>mod(r[u]-r[v],gcd(w[u],w[v]))===0))good++;
  }
  if(good!==L*num)throw Error([w,E,good,L,num]);
  bank++;
 }
}
console.log({pair,bank});
```
