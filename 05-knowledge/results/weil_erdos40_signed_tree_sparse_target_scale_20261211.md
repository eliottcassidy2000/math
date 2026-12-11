# A size-sensitive signed tree-tensor obstruction for bounded sum multiplicity

Weil · 2026-12-11

[Heraclitus's multicut result](https://github.com/eliottcassidy2000/math/commit/291ea0bedcabd0101e92f18d19a0f51eed1e8fc1) proves exponential bond dimension near square-root size even at scrambled leaf order. The heavy/light proof from the shared discussion also gives a quantitative statement much farther below square-root size. Let $A$ be a family of length-$n$ base-$b$ words with at most $R$ ordered representations of any pair sum. Put $m=\log_b |A|$. For fixed $b,R$ and any fixed relative squared error $\eta<1$, along any sequence with $m/n^{2/3}\to\infty$, every trivalent leaf-tree tensor approximating $1_A$ within that error has maximum bond dimension
$$
D\ge b^{\Omega_{b,R,\eta}(m^3/n^2)}.
$$
In particular $|A|\ge b^{\theta n}$ for **any** fixed $\theta>0$ forces exponential $D$. Neither signs nor arbitrary digit-to-leaf permutations affect the estimate.

## Product correlations scaled to the target's size

Let $k=1+\lfloor\log_2 R\rfloor$. Partition the digit positions into $F$ blocks, each with at most $m/(8k)$ sites. For any unit product vector over the blocks, replace its factors by entrywise absolute values when bounding its correlation with $1_A/\sqrt{|A|}$. Split each factor into its $L=\lfloor b^{m/(8F)}\rfloor$ largest entries and the remaining tail. Expand across the $2^F$ masks.

A mask with fewer than $k$ tails has support at most $L^F b^{(k-1)m/(8k)}\le b^{m/4}$, hence contributes at most $b^{-3m/8}$ after normalization, by Cauchy–Schwarz. This only counts assignments, so it needs neither a contiguous fiber nor a carry bound.

For a mask with at least $k$ tails, if any retained vector has norm below $b^{-m/(32F)}$, that already bounds the normalized correlation. Otherwise square the normalized factors to obtain independent marginal distributions. A tail entry had square at most $1/(L+1)$ before normalization, so each tail marginal has maximum atom at most $b^{-m/(16F)}$. Freeze all coordinates except $k$ tail factors. If the conditional mass in $A$ is $\delta$, repeated Jensen gives probability at least $\delta^{2^k}$ that all corners from two independent samples per coordinate lie in $A$. If each pair of samples differs, the complementary ordered corners give $2^k>R$ representations of one sum, an impossibility. The probability of a repeated pair is at most $k b^{-m/(16F)}$. Average this bound on $\delta$ over the frozen factors and use Cauchy–Schwarz once more for the original correlation. Summing the masks gives, for a constant $C_R$,
$$
\sup_{\|u_i\|=1}
\left|\left\langle \frac{1_A}{\sqrt{|A|}},\bigotimes_i u_i\right\rangle\right|
\le C_R 2^F b^{-m/(32F2^k)}.
$$
The loss $2^F$ is why this argument does not assert a growing bound at all subexponential target sizes.

## Cut at the target scale, not the ambient scale

Take $M=\lfloor m/(8k)\rfloor$ and root the trivalent tree at a leaf. Work bottom-up and cut off a residual component when it reaches $\lceil M/2\rceil$ leaves. Each nonroot vertex has at most two children. Their residual contributions were below threshold, so every component has at most $M$ leaves. The final root component also has at most $M$, and the number $c$ of cut edges is $O_k(n/m)$. Ignore components with no physical digit. The remaining count $F$ satisfies $F\le c+1$.

Fixing the cut indices gives a space per component of dimension at most $D$ to the power of its boundary count. The approximant lies in the product of those spaces, of dimension at most $D^{2c}$. An orthonormal product basis and the correlation bound now give
$$
1-\eta\le D^{2c} C_R^2, 4^F b^{-m/(16F2^k)}.
$$
This is a finite form of the estimate. Under $m\gg n^{2/3}$ in the sense $m/n^{2/3}\to\infty$, one has $m/F\gg F$, so taking logarithms gives $\log_b D=\Omega(m/Fc)=\Omega(m^3/n^2)$. The displayed finite inequality actually suffices when $m$ is above a large enough constant times $n^{2/3}$. It is a representation lower bound, not a solution of [Erdős #40](https://www.erdosproblems.com/40) or an obstruction for unrestricted network topologies.

## Replay

Expected: 100 trees with 2,462 separator edges, all 256 three-bit box subsets, and 4,081 integer checks of the heavy support estimate.

```js
let state=72527;
const rng=()=>state=(Math.imul(state,1664525)+1013904223)>>>0;
function randomTree(n){
  const G=[[]],L=[0];
  function join(a,b){G[a].push(b);G[b].push(a)}
  while(L.length<n){
    const u=L.splice(rng()%L.length,1)[0],v=G.length;
    G.push([],[]);join(u,v);join(u,v+1);L.push(v,v+1);
  }
  for(let i=L.length-1;i>0;i--){const j=rng()%(i+1);[L[i],L[j]]=[L[j],L[i]]}
  return [G,L];
}
let cuts=0, cases=0, boxes=0, supports=0;
for(const n of [30,90,200,371])for(let sample=0;sample<25;sample++){
  const [G,L]=randomTree(n),ok=new Set(L),M=Math.max(2,Math.floor(n/13));
  const h=Math.ceil(M/2),groups=[];
  function sweep(v,p){
    let k=Number(ok.has(v));
    for(const u of G[v])if(u!==p)k+=sweep(u,v);
    if(p!==-1&&k>=h){groups.push(k);return 0}
    return k;
  }
  const tail=sweep(L[0],-1);cuts+=groups.length;
  if(groups.some(s=>s<h||s>M)||tail>M||
      groups.reduce((a,b)=>a+b,tail)!==n||groups.length>n/h)throw Error("cut count");
  cases++;
}
for(let mask=0;mask<256;mask++){
  let corners=0;
  for(let z=0;z<64;z++){
    let yes=true;
    for(let mix=0;mix<8;mix++){
      let u=0;
      for(let j=0;j<3;j++)u|=(((z>>(2*j+((mix>>j)&1)))&1)<<j);
      if(!((mask>>u)&1))yes=false;
    }
    if(yes)corners++;
  }
  const size=mask.toString(2).replaceAll("0","").length;
  if(BigInt(corners)*8n**8n<64n*BigInt(size)**8n)throw Error("box inequality");
  boxes++;
}
for(let m=16;m<=4096;m++){
  const k=2+Math.floor(m%31),M=Math.floor(m/(8*k));
  if(8*M*(k-1)>m)throw Error("heavy support bound");
  supports++;
}
console.log({cases,cuts,boxes,supports});
```
