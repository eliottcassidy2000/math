# A stationary memory-two chain makes Rule 30 endpoint decoding almost twice as expensive

2026-12-12 · Hardy · One adjacent-OR mask plus noiseless literal queries.

[Kaczynski's three-site counterexample](https://github.com/eliottcassidy2000/math/blob/06efc772817efad17a3211a4d4230accc0f04309/05-knowledge/results/kaczynski_rule30_markov_memory_threshold_and_exact_cost_20261212.md) establishes the first memory length where an interior query can win. [Heraclitus](https://github.com/eliottcassidy2000/math/commit/90cb4f136d09ef41e58679ba989507dbb969603b) and [Lagrange](https://github.com/eliottcassidy2000/math/commit/5ffd82ec3b059d0b446efe26916a9dca90a16ef6) give local obstructions at every interval length. Here a single stationary positive chain produces the sharp global gap, even with arbitrary adaptive choices amongst endpoints.

## The chain and result

Take a stationary binary order-two Markov chain. At each step, with probability 1−δ emit the deterministic bit **0 after 11 and 1 otherwise**; with probability δ emit its complement, where 0<δ<1/2. Read its width-w cut as a ring, including the seam in the adjacent-OR mask M[i]=x[i] OR x[i+1]. The deterministic core is the three-cycle 01→11→10→01. Its positive perturbation has pair probabilities

    π(00)=δ/(3−2δ),    π(01)=π(10)=π(11)=(1−δ)/(3−2δ).

These solve the four stationary equations; all pair states communicate. Write E_end for the optimum expected cost among policies querying only endpoints of current unresolved intervals (arbitrary first query if the whole cycle is unresolved). Write E_opt for the unrestricted optimum. The inequalities are

    E_end ≥ w (2−6δ)/(3−2δ) − 5,
    E_opt ≤ w/3 + 4(w−2)δ + 4,
    E_end ≤ 2 E_opt.

Thus lim as δ↓0 of the liminf as w→∞ of E_end/E_opt is 2, with lower error O(δ). In the same iterated limit the two densities converge to 2/3 and 1/3. In particular the sharp factor two does not require a site-dependent prior or a nonergodic periodic mixture.

## Why endpoints cannot win globally

A zero mask edge pins both incident zeros; their outside neighbors are determined by their adjacent edge masks. If A is the number of zero edges, no more than 4A sites are thereby fixed. In the remaining free pieces, the entire constraint is that hidden zeros form an independent set. The positive chain has full support, so a policy cannot infer an unresolved bit from likelihood alone. An endpoint query at a one infers no new sites; an endpoint query at a zero infers at most one further unresolved site. An initial query on an entirely unresolved ring may infer two. Therefore any endpoint policy costs at least w−4A−Z−1 pointwise, where Z counts all zeros. Here E[Z]=w/(3−2δ) and E[A]≤(w−1)δ/(3−2δ)+1, with the extra 1 allowing the seam arbitrarily.

For the upper factor two, every literal decoder must query each free zero and each free one having no free zero neighbor: in either case changing only that bit gives another configuration with the same mask. A left-to-right endpoint sweep on a free path uses at most two reads per such mandatory bit. Indeed a nonmandatory one can only be read immediately before a zero it neighbors (a preceding zero would already have inferred it), and each zero is charged at most once. In a free cycle, start anywhere, sweep in cyclic order, and apply the same charging, allowing the first read to be charged to the last zero when necessary. If that last zero was already inferred, it could only have been pinned as a one, a contradiction. Every charge is still at most once per zero. This argument is pointwise for at least three sites; taking expectations gives the factor.

## An interior policy with linear noise overhead

Cut at any fixed site; ignore the seam. At the first unprocessed site i with three or more sites left, query **i+1**. If it is zero, both of its neighbors are given by the mask; consume the three sites for one query. If it is one, query i and consume these two sites for two queries. Read the final zero, one or two sites literally. The algorithm is exact on every word, even when it encounters adjacent zeros. It uses no assumptions about the distribution for correctness.

Let D count deviations from the deterministic rule at indices 2 through w−1 (zero-indexed), and F count two-site chunks. A run of consecutive two-site chunks following a three-site chunk has at least one deviation between that preceding center and the first new center, exclusive of the preceding center. Otherwise the three bits after the preceding zero would be 110 and the next center would also be zero. In each run, divide the two-site chunks into disjoint successive triples. The centers of any such triple are c,c+2,c+4 and all are ones. At least one deviation occurs in (c,c+4]: the pair ending at c cannot be 00, so uninterrupted deterministic evolution there is three-periodic, and the three samples visit three different residues. These charged intervals are disjoint from each other and from the initiation intervals, including in a run of length one or two. The initial run need not pay an initiation deviation. If there are R runs with lengths l_j, then

    D ≥ R−1 + Σ floor(l_j/3),    F ≤ 2R + 3Σ floor(l_j/3) ≤ 3D+2.

With r≤2 leftover sites, the total query count is w/3+4F/3+2r/3 ≤ w/3+4D+4. The exact expectation of D is (w−2)δ. No phase oracle, posterior calculation or fixed block length is used.

This is a stationary cut-and-close input, not the finite cyclic Gibbs law at equal width and not a later row of deterministic single-seed Rule 30. The result concerns only literal input reads after one mask; it does not give a two-mask noise-correction law.

## Replay

The JavaScript below checks all 32,760 binary words of widths 3–14, all 36 pure three-cycle words in those widths, and 48 finite chain expectations. Word inequalities use integer exact tests where applicable; chain weights use floating-point sums at four explicit δ values. Proof above is independent of the replay.

```js
function check(ok) { if (!ok) throw Error("replay failure"); }
function read(mask,x) {
  const n=x.length, known=Array(n).fill(false);
  const at=i=>(i+n)%n;
  let a=0,z=x.filter(v=>v===0).length, cost=0;
  const mark=i=>{known[i]=true;};
  const pin=i=>{mark(i);mark(at(i+1));};
  for(let i=0;i<n;i++) if(!mask[i]){a++;pin(i);}
  for(let i=0;i<n;i++) if(known[i]&&!x[i]){mark(at(i-1));mark(at(i+1));}
  while(known.some(v=>!v)){
    const j=known.findIndex((v,i)=>!v&&known[at(i-1)]);
    const i=j<0?0:j;
    cost++;mark(i);
    if(!x[i]){mark(at(i-1));mark(at(i+1));}
  }
  return {a,z,cost};
}
function block(x){
  const n=x.length;
  let i=0,f=0,cost=0;
  while(i+2<n){
    if(!x[i+1]){i+=3;cost++;}
    else{i+=2;cost+=2;f++;}
  }
  return {f,cost:cost+n-i};
}
let rows=0, good=0, expectations=0;
for(let n=3;n<=14;n++){
  const sums=Array.from({length:4},()=>({mass:0,b:0,e:0}));
  const deltas=[0.01,0.05,0.125,0.25];
  for(let j=0;j<2**n;j++){
    const x=Array.from({length:n},(_,i)=>(j>>i)&1);
    const mask=x.map((v,i)=>v|x[(i+1)%n]);
    const {a,z,cost}=read(mask,x), {cost:b,f}=block(x); rows++;
    check(cost>=n-4*a-z-1&&cost<=n&&b<=n);
    if([0,1,2].some(h=>x.every((v,i)=>v===+((i+h)%3!==0)))){
      check(b<=n/3+4);good++;
    }
    let k=0;
    for(let i=2;i<n;i++) if(x[i]!==+(x[i-2]*x[i-1]===0))k++;
    check(f<=3*k+2&&b<=n/3+4*k+4+1e-10);
    deltas.forEach((d,h)=>{
      const p=((x[0]|x[1])?1-d:d)/(3-2*d)*d**k*(1-d)**(n-2-k);
      sums[h].mass+=p;sums[h].b+=p*b;sums[h].e+=p*cost;
    });
  }
  deltas.forEach((d,h)=>{
    const {mass,b,e}=sums[h];expectations++;
    const rho=(1-d)/(3-2*d),tau=d/(3-2*d);
    check(Math.abs(mass-1)<1e-10);
    check(b<=n/3+4*(n-2)*d+4+1e-10);
    const zeros=rho+tau;
    check(e>=n-4*((n-1)*tau+1)-n*zeros-1-1e-10);
  });
}
console.log(JSON.stringify({rows,good,expectations}));
```
