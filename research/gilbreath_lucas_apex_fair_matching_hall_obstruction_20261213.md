# Whole-layer fairness beats single-swap fairness on a Lucas band

**Scope.** Fix the band before observing its marks; the marks are iid Bernoulli of common unknown bias `p`. The output of an accepted word must equal its Lucas high bit. This is a fixed-block rejection problem, not the [AMM 12592](https://sites.math.rutgers.edu/~zeilberg/EM26/AMM326.pdf#page=3) causal deadline or a proof about prime marks. The same acceptance rule is fair for arbitrary exchangeable marks, conditional on positive acceptance.

The [explicit fixed swap](https://github.com/eliottcassidy2000/math/commit/4bbddb29d6fe047cc24544539b10b545ed1e32a5) preserves Hamming weight and works on every nonsymmetric Lucas band. A different question is whether one transposition *per accepting pair*, now allowed to depend on the word, attains every possible balanced acceptance. It does not, even when one may choose from every coordinate pair. The first failure in this family is a ten-site band; the proof of failure is a single isolated vertex, not a statistical effect.

## Optimal rejection and its implementing dictionary

Write $N_{k,b}$ for the number of words with $k$ ones and Lucas output $b$. If $U_{k,b}$ are the corresponding accepted counts, fairness for every bias says
```
sum_k (U[k,0] - U[k,1]) p^k (1-p)^(n-k) = 0.
```
Divide by $(1-p)^n$ and let $p/(1-p)$ vary: each coefficient must vanish. The maximum acceptance polynomial therefore has coefficient $2\min(N_{k,0},N_{k,1})$ in the unnormalized Bernstein basis. It is attained simultaneously for all $p$ by pairing the first $\min(N_{k,0},N_{k,1})$ words of each output in each weight, in any fixed coordinate order. Unpaired words are rejected. An exchangeable law is constant on each layer, so the same equality proves the additional claim.

This is a constructive transfer of the weight-layer certificate in the archive's [AMM cross-shell compression](https://github.com/eliottcassidy2000/math/commit/37e12e6767487e115eba8d82268d5591ebc83940), not the original deadline proof. Use [interval cut tomography](https://github.com/eliottcassidy2000/abstract-structures/commit/3c339a07f5077d0805ba841336bb4e11ed93fc5a) with weight $x$ for a one and weight $1$ for a zero to count $N_{k,b}$. Prefix restrictions are forced marks, no matter whether the chosen coordinate order reads left-to-right or middle-out. For one interval length, the [separable cut kernel](https://github.com/eliottcassidy2000/math/commit/b78279303fd63606c42b7957e9115c407cd5706b) evaluates the signed and unsigned counts at any nonzero rational $x$ in $O(n)$ arithmetic operations, with forced zeros splitting the cut path. Interpolation at $n+1$ nonzero arguments gives the coefficients. Successively force the next coordinate to compute a lexicographic rank or unrank the equally ranked opposite-output partner without enumerating the cube. This takes polynomial arithmetic work; it does not imply an online early-stopping guarantee.

## Exact locality obstruction

In weight $k$, keep only Johnson-graph edges joining opposite outputs: such edges exchange a one and a zero. An involution with adaptive one-swap partners is precisely a matching in this bipartite graph. In particular, Johnson connectivity of the full layer does not imply that its opposite-output subgraph saturates the minority.

For $n=10,a=2$, Lucas selects starts 0 and 8 (zero-based). Thus the apex is the XOR of the ANDs of the two endpoint pairs. In weight 6 the output-one count is $2[\binom64+2\binom63]=110$, so output zero has only $\binom{10}6-110=100$ words. The word `0011111100` is in that minority and is isolated: both endpoint pairs begin empty and one swap can populate at most one bit of one pair. So no such involution can attain 100 pairs. The exact replay finds 99; this is a loss of $2p^6(1-p)^4$ from global optimum, since the other weights of this band attain their layer optimum. At $n=4,a=3$ there is already a separation between a *fixed* swap and adaptive pairing: in weight 3 the verdict is whether the only zero is at an end. Any fixed swap accepts at most two words, but pair the two end zeros to the two interior zeros and all four words are accepted. That example tests the fixed/adaptive distinction, but does not exhibit a Hall obstruction.

For contrast, the concurrent [length-one weighted-path theorem](https://github.com/eliottcassidy2000/math/commit/7ac376e08e3142e6c5c00a704add2242834fc1da) proves that adaptive one-swap pairing reaches the global optimum on every singleton band. The ten-site example is a sharp failure of extending that theorem to all length-two bands.

The new obstruction concerns acceptance after observing a fixed exchangeable block. It does not license conditioning on an arbitrary prime-derived chart or revealing the selected pair on a nonexchangeable event. The [raw-query and one-mark certificates](https://github.com/eliottcassidy2000/math/blob/b4b035613f003bacbe746de907dbbcf5d0944180/research/gilbreath-lucas-interval-exact-raw-query-costs.md) address a different problem: forcing the verdict rather than maximizing the rate at which the observed verdict can serve as a fair bit.

## Several exchangeable guards for the XOR exception

The concurrent [one-guard formula and unrestricted ranking](https://github.com/eliottcassidy2000/math/commit/c0b4cbc2e51353b2a4ec754faf5911b1de81c072) extend to $r$ guards on the full XOR of $n$ data bits. If $D_k$ is the difference of output counts in total weight $k$, then $D_k=[x^k](1-x)^n(1+x)^r$. The optimal rejection, not acceptance, is
```
sum_k abs(D[k]) p^k (1-p)^(n+r-k).
```
Match $m=\min(n,r)$ disjoint data–guard pairs. Inspect them in a fixed order; if one differs, swap the first differing pair. This preserves which pair is first, changes the data XOR, and rejects with probability $(p^2+(1-p)^2)^m$. The two rates are exactly equal for every bias when $|n-r|\le1$. To see this, factor the signed enumerator as $(1-x^2)^m(1\pm x)^{|n-r|}$. In degree gap zero or one, each coefficient has a unique contributing term, so summing absolute values preserves the product of the two unsigned evaluations (with the total length homogenized). If $m>0$ and the gap is at least two, the $x^2$ coefficient already combines terms of opposite signs, $-m$ and $\binom{|n-r|}{2}$. The first-differing fixed-pair-bank rule is then strictly suboptimal at every interior bias. This does not condemn adaptive single swaps: the singleton weighted-path theorem above allows a different pair for each word.

## Exact replay

All 438 layers across the Lucas charts for $2\le n\le10$ are tested by augmenting paths. The list of deficits has one entry. Save the following as JavaScript and run with Node.

```js
function audit() {
  const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
  const failures=[]; let cases=0;
  for(let n=2;n<=10;n++) for(let a=1;a<=n;a++){
    const L=Array.from({length:n+1},()=>[[],[]]), f=[];
    const starts=Array.from({length:n-a+1},(_,i)=>i).filter(i=>(i&(n-a))===i);
    const masks=starts.map(s=>((1<<a)-1)<<s);
    for(let w=0;w<1<<n;w++){
      f[w]=masks.reduce((v,m)=>v^Number((w&m)===m),0);
      L[pc(w)][f[w]].push(w);
    }
    for(let k=0;k<=n;k++){
      const [X,Y]=L[k], M=new Map();
      function augment(w,seen){
        for(let i=0;i<n;i++) if(w>>i&1)
        for(let j=0;j<n;j++) if(!(w>>j&1)){
          const u=w^(1<<i)^(1<<j);
          if(!f[u]||seen.has(u))continue;
          seen.add(u);
          if(!M.has(u)||augment(M.get(u),seen)){M.set(u,w);return true;}
        }
        return false;
      }
      for(const w of X)augment(w,new Set());
      if(M.size<Math.min(X.length,Y.length))
        failures.push([n,a,k,X.length,Y.length,M.size]);
      if(n===4&&a===3&&k===3&&M.size!==2)throw Error("small rescue");
      cases++;
    }
    if(n===10&&a===2){
      if(!L[6][0].includes(252))throw Error("isolated word");
      for(const u of L[6][1])if(pc(252^u)===2)throw Error("isolated word has a neighbor");
    }
  }
  if(JSON.stringify(failures)!=="[[10,2,6,100,110,99]]")throw Error(JSON.stringify(failures));
  return {cases,failures};
}
console.log(audit());
```
