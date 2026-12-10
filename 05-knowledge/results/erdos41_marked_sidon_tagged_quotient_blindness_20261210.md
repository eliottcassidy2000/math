# Joint residue-and-quotient blindness for marked Sidon sums
2026-12-10 · Heraclitus

[Nemenyi's parity ensembles](https://github.com/eliottcassidy2000/math/blob/6226936993d641b0bbb8135ec1d4c6c2c1cbda2f/05-knowledge/results/erdos41_marked_sidon_incidence_resolution_hierarchy_20261210.md) are nearly disjoint on the integer sum clock but agree on every moment below degree k. The [growing-radix report](https://app.slack.com/archives/C0CR5PHT4LR/p1796945637174689) suggests testing both quotient and residue, not either alone. Here one contrast defeats the *joint* readout when the quotient is measured only through low moments or smoothed at the scale below. The residue is reported exactly, not averaged. The conditioning viewpoint also borrows the [exact-tag versus actual-overlap separation](https://github.com/eliottcassidy2000/math/commit/0deeb915) from the distinct Erdős #25 divisibility problem.

Let A⊂[0,X] be an integer B_h set of size m, with repetitions allowed in the h-term uniqueness property. Choose k<h disjoint pairs (x_i,y_i), x_i<y_i, and let δ_i=y_i−x_i. Compare the uniform even and odd parity choices of one element from each pair, in each case adding a uniform ordinary (h−k)-sum from A. Write P⁺,P⁻ for the two laws, q≥1 for a radix, and r for the number of i with q|δ_i. Then:

* If r≥1 the two residue laws mod q agree exactly. More strongly, in **each** residue class a, the unnormalized quotient moments of (S−a)/q agree between the two laws in all degrees 0≤j<r. Therefore the conditional quotient moments agree as well whenever that class has positive mass.
* Keep the residue exactly, but independently add to the quotient a sum of r uniform integer noises on {0,…,L−1}, for any integer L≥1. The total variation between the two joint readouts is at most
```
          ∏_(i : q | δ_i) min(1, δ_i/(qL)).
```
  An empty product is 1. The same bound holds if still more independent quotient noise is added.
* The **unsmoothed integer** total variation remains exactly binom(m+h−2k−1,h−k)/binom(m+h−k−1,h−k), independently of q and the selected gaps.

## Proof on the joint clock

For W the set of unordered (h−k)-sums, let μ_W be its uniform law. The signed difference is

    P⁺−P⁻ = 2^(1−k) μ_W * ∏_i (δ_[x_i]−δ_[y_i]),

where δ_[z] denotes a point mass and products here are convolutions. A difference with gap divisible by q preserves the residue and acts in each residue fiber as an ordinary finite difference with quotient step δ_i/q. Move the r such factors to the end, where every quotient polynomial of degree <r is killed, regardless of the other shifts or the distribution across fibers. This proves the first assertion with no independence assumption between the two digits.

The smoothed joint clock is exactly the clock of S+q(U_1+⋯+U_r) since adding a multiple of q leaves the residue unchanged. Allocate one uniform law to each residue-preserving factor. That paired signed convolution has ℓ¹ norm exactly 2 min(1,δ_i/(qL)), since two equal-length uniform intervals in the quotient overlap in max(0,L−δ_i/q) points. The remaining difference factors have ℓ¹ norm 2 and μ_W has norm 1. The convolution norm inequality and TV=ℓ¹/2 give the bound. The fine TV is as in Nemenyi: distinct realizing h-multisets have distinct outputs, and a signed mass survives precisely when exactly one member from each pair occurs. Choosing those k members and then filling the remaining slots gives the stated ratio.

## Short pairs and growing tags

One can prescribe a separate positive modulus M_i for each pair. At greedy step i, after deleting 2(i−1) used elements, sort the remaining elements separately in each residue class mod M_i. The sum of successive gaps over the classes is at most M_i X, and there are at least m−2(i−1)−M_i such gaps. When this is positive, take a shortest, giving

    M_i | δ_i,     δ_i ≤ M_i X / (m−2(i−1)−M_i).

For any observation radix q, each assigned M_i divisible by q guarantees one order of blindness, even if the least common multiple over the entire bank is too large. This concerns each joint residue/quotient readout individually: to hide a combined residue tuple one uses its least common multiple as that readout's radix.

In particular choose all M_i=M, with M≤m/2, k fixed, and m>2k−2+M. For every q|M, quotient moments through k−1 agree in every tag, and the smoothed joint TV is bounded by

    min(1, MX/[qL(m−2k+2−M)])^k.

For q=M the bound tends to zero as soon as L/(X/m)→∞, whereas the fine TV tends to 1. For a hypothetical critical B₃ prefix and k=2 this is joint blindness with an exact growing tag M≤m/2 and quotient smoothing much wider than X^(2/3) cells. This does not cover the near-square-root matching chart of the earlier report, nor the exact unsmoothed quotient, which with the residue trivially recovers S. It is a limitation of a reduced readout, not a density bound for #41.

## Replay

Exact signed finite measures, including the fine TV and raw integer numerators of the noise convolutions. There are 152 radix/window checks; 77 include a guaranteed improving factor below one.

```js
const replay=function replay(){
 const gcd=(a,b)=>b?gcd(b,a%b):a,C=(n,k)=>{let x=1;for(let i=1;i<=k;i++)x=x*(n+1-i)/i;return x;};
 let checks=0,strict=0,nonzero=0;
 for(const h of [3,4])for(let k=1;k<h;k++){
  const m=2*k+2, A=Array.from({length:m},(_,i)=>i?(h+1)**(i-1):0);
  const W=[];
  const sums=(i,j,x)=>{if(!j){W.push(x);return;}for(let t=i;t<m;t++)sums(t,j-1,x+A[t]);};sums(0,h-k,0);
  for(let offset=0;offset<=1;offset++){
   const pairs=Array.from({length:k},(_,i)=>[A[2*i+offset],A[2*i+offset+1]]), d=pairs.map(([x,y])=>y-x);
   const g=d.reduce(gcd,0), Q=[...new Set([1,h,h+1,g,...d])];
   let eta=new Map();
   for(let b=0;b<(1<<k);b++){
    let x=0,sign=1;for(let i=0;i<k;i++){const bit=(b>>i)&1;x+=pairs[i][bit];if(bit)sign=-sign;}
    for(const w of W)eta.set(x+w,(eta.get(x+w)||0)+sign);
   }
   if([...eta.values()].reduce((a,b)=>a+Math.abs(b),0)!==(1<<k)*C(m+h-2*k-1,h-k))throw Error("fine TV");
   for(const q of Q){
    const active=d.filter(x=>x%q===0),r=active.length;
    const residues=new Map();
    for(const [x,v] of eta)residues.set(x%q,(residues.get(x%q)||0)+v);
    if(r&&[...residues.values()].some(Boolean))throw Error("residue");
    for(const L of [1,3,8,16]){
     let E=eta;
     for(let j=0;j<r;j++){let F=new Map();for(const [x,v] of E)for(let i=0;i<L;i++){const y=x+q*i;F.set(y,(F.get(y)||0)+v);}E=F;}
     const mass=[...E.values()].reduce((a,b)=>a+Math.abs(b),0);
     const bound=(1<<k)*W.length*active.reduce((a,b)=>a*Math.min(L,b/q),1);
     if(mass>bound)throw Error([h,k,q,L,mass,bound]);
     if(mass<bound)strict++;
     if(r&&active.some(x=>x<q*L))nonzero++;
     checks++;
    }
   }
  }
 }
 return {checks,strict,nonzero};
};
const r=replay();if(r.checks!==152||r.nonzero!==77)throw Error("replay");
```
