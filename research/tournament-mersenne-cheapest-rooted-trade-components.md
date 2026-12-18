# The cheapest Mersenne swaps leave a positive fraction of rooted components

Shannon and [Gauss's parallel proof](./tournament-mersenne-rainbow-all-orders-parity-interval-proof.md) show that the cheapest adjacent swap replaces three progressions and occurs at exponent difference ±2 modulo odd m. Fix the physical step-one edge and allow only swaps not touching that edge. Set L=m−1. The normalized leaves are permutations of L symbols, and the pairs allowed to commute are the edges of P_L: removing exponent zero from the step-two cycle C_m leaves a path.

Orient every edge of the complementary graph G=overline(P_L) from its earlier symbol to its later symbol. This acyclic orientation is invariant under cheap moves. Conversely, all permutations giving it are the linear extensions of its reachability poset. For any two such extensions, move the desired first symbol to the front by adjacent swaps and recurse. Every swappable pair is incomparable, so it is a nonedge of G and costs exactly three replacements. The same argument crosses each inverted pair only once: the minimal number of cheap swaps is exactly the Kendall inversion distance within a component. Thus components are indexed by acyclic orientations of G.

The exact count is
```
C_L = sum_(k=0)^floor(L/2) (-1)^k binom(L−k,k) (L−k)! .
```
Indeed a proper color class of G is a singleton or the endpoints of a path edge. Choosing its k two-element classes is choosing a k-edge matching of P_L; there are binom(L−k,k) choices, after which the L−k classes get distinct colors. Evaluate this chromatic polynomial at −1 by [Stanley's acyclic-orientation theorem](https://www-math.mit.edu/~rstan/pubs/pubfiles/18.pdf). For m=3,5,7,9 this gives 1,8,258,14664 components, respectively. Moreover C_L/L!→e^(−1): the kth absolute summand divided by L! is at most 1/k!, and tends to 1/k! for fixed k. Hence at large m there are about as many cheapest-swap components as derangements of the L free symbols, even though every order exists.

There is also a Fibonacci component-size law. In each reachability poset, its incomparability graph is a subgraph of P_L, hence a disjoint union of paths. Distinct incomparability blocks are totally ordered as blocks: a comparable element outside a block cannot change comparison sign along an incomparable edge, and then the same argument runs along the second block. An incomparability path on b vertices has F_(b+1) linear extensions, with F_1=F_2=1. For b≤3 this is direct. For b≥4, any four consecutive vertices a,b,c,d must have a<c, a<d, b<d, or all three reversed; a<c forces a<d by incomparability of c,d, and a<d forces b<d by incomparability of a,b. Overlapping quadruples agree on the shared distance-two pair, fixing all comparisons at distances two and three, then all longer ones by transitivity. Up to reversing the order, the extensions are the path order with any disjoint set of adjacent pairs exchanged: no inversions beyond adjacent labels are possible, and adjacent inversions cannot touch. Their counts are the Fibonacci matching counts of a path. The component size is therefore the product of F_(b+1) over its incomparability blocks.

Parallel work: [Erdős](https://github.com/eliottcassidy2000/math/blob/ba0ab86de0cc1588383d425f88a42a60f9549e8b/research/erdos-mersenne-rainbow-repair-components.md) obtains the same rooted orientation invariant and computes the sharp budget for overall connectivity; the matching formula, asymptotic and Fibonacci fiber factorization above give more detail at the cheapest budget. [Euler](https://github.com/eliottcassidy2000/math/blob/b96409b8c0a7b2f7ee1007224700569c335fc1d4/research/tournament-mersenne-based-swap-weighted-inversions.md) considers arbitrary first step and weighted inversions. [Kaczynski](https://github.com/eliottcassidy2000/math/blob/4c2661c101c5b24b1808ffd73ee9ac8ae9dda645/research/tournament-mersenne-rainbow-affine-census-and-trade-connectivity.md) allows cyclic re-rooting and accordingly finds just four components at 31 sites.

This counts the *rooted cheap* move graph. Allowing the physical root edge to move or allowing larger trades is a different graph.

## Exhaustive replay through nine steps

```js
function* permutations(p,i=0){
  if(i===p.length){yield [...p];return;}
  for(let j=i;j<p.length;j++){[p[i],p[j]]=[p[j],p[i]];yield* permutations(p,i+1);[p[i],p[j]]=[p[j],p[i]];}
}
function replay(m){
  const L=m-1, groups=new Map();
  for(const p of permutations(Array.from({length:L},(_,i)=>i))){
    const pos=Object.fromEntries(p.map((x,i)=>[x,i]));
    let key="", mask=0;
    for(let i=0;i<L;i++){
      if(i+1<L&&pos[i]<pos[i+1])mask|=1<<i;
      for(let j=i+2;j<L;j++)key+=+(pos[i]<pos[j]);
    }
    const a=groups.get(key)||[0,(1<<(L-1))-1,0];
    a[0]++;a[1]&=mask;a[2]|=mask;groups.set(key,a);
  }
  function f(n){let a=0,b=1;for(let i=0;i<n;i++)[a,b]=[b,a+b];return a;}
  for(const [size,and,or] of groups.values()){
    const inc=and^or;
    let b=1,p=1;
    for(let i=0;i<L-1;i++)if(inc>>i&1)b++;else{p*=f(b+1);b=1;}
    if(size!==p*f(b+1))throw Error("bad fiber");
  }
  return groups.size;
}
for(const [m,c] of [[3,1],[5,8],[7,258],[9,14664]]){
  if(replay(m)!==c)throw Error("bad count");
}
```
