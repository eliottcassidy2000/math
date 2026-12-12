# Random tournament hubs save (2+√2) log₂ n spare reds

Let T_n be a uniform random labelled tournament on n vertices, with one independent fair orientation per unordered pair. Build the [directed hub](nemenyi_erdos151_hub_detours_directed_pathwidth_20261212.md) using T_n and repair from its all-left minimum palette to its all-right minimum palette. If B_n is the optimal spare-red budget even with arbitrary detours and scratch edges, then

    (n − B_n) / log₂ n → 2+√2.

This holds in probability and almost surely for a nested uniform random tournament (indeed for any common coupling with the given marginals). It gives a typical repair cost, not a proof of Erdős #151.

## Deterministic matrix dictionary
For a tournament T of order n, write s=n−B(T). By [Shannon's nested suffix criterion](https://github.com/eliottcassidy2000/math/blob/e3ad6363c6959079df06cd62b7efa193b855da65/05-knowledge/results/shannon_erdos151_tournament_suffix_paley_hub_budget_20261212.md), saving at least s is equivalent to an ordered suffix in which the last r vertices, for 1≤r≤s, have at least s+1−r common beaters. The extra one appears because B is directed pathwidth plus one; cuts with r≥s+1 need no beaters.

Equivalently there are separately distinct lists x₁,…,x_s and y₁,…,y_s, which may overlap across lists, with

    x_i → y_j whenever i+j ≤ s+1.

To see this, order the suffix backward as y₁,…,y_s. Choose x₁ among the common beaters of all s, then x₂ among beaters of the first s−1, and so on. The sets of candidates increase and at step i have size at least i. Conversely a staircase supplies distinct beaters x₁,…,x_{s+1−r} for the first r columns; put the y-list in reverse at the end of any vertex order.

Even when the two lists overlap, all **demanded unordered pairs are distinct**. There can be no required self-loop. A repeated unordered pair would have to point in opposite ways, since entries in each list are distinct. The opposite demands would make the staircase unrealizable. Equivalently, in a feasible pattern no such overlap of cells can occur. This is the step that permits a first moment directly on the antisymmetric tournament board.

## Upper bound
Take the first r rows and columns of the staircase with r=round(s/√2). The r-by-r corner demands E=r²−binom(2r−s,2) arrows for large s. There are at most n^{2r} choices of the two ordered lists (allow all cross-list identifications). Infeasible choices have probability zero; the others have probability 2^{−E}. Because E/(2r)=(1−1/√2)s+O(1), the union bound is exp(−Ω((log n)²)) when s reaches (2+√2+ε)log₂ n. A longer staircase has a sub-staircase of the specified order.

## Lower bound and summable tails
Split the vertices into two disjoint banks of size floor(n/2) and read the cross orientations as an iid Bernoulli matrix, marking an arrow in the requested direction with a zero. By [Izhakian, Janson and Rhodes, Theorem 1.2](https://doi.org/10.1090/S0002-9939-2014-12301-X), the largest permuted triangular zero pattern in such a matrix has asymptotic order (2+√2)log₂ n in probability. Their above-diagonal zero condition implies the desired weak triangular pattern with the loss of at most one row and column: from a k-by-k above-diagonal-zero matrix, keep rows 1,…,k−1 and columns k,…,2 in that order. Those zeros give a valid disjoint-bank staircase of order k−1. In the upper bound repeated labels were allowed across banks; this lower bound does not need repeats.

For almost-sure convergence, fix ε>0 and take δ>0 small enough that (2+√2−ε/2)(1−δ)>2+√2−ε. Apply the same lower bound separately within disjoint label blocks of size floor(n^{1−δ}), each with its own two banks. For large n each block reaches the full target (2+√2−ε)log₂ n with probability at least 1/2. The internal orientations are independent across blocks. Thus failure probability is at most 2^{−floor(n/floor(n^{1−δ}))}; both tails are summable. Borel–Cantelli for countably many ε gives the stated almost-sure result.

## Archive leads
- Shannon's **23**-vertex hub meets the **23** deep-hole types in the October [Leech cusp swap audit](https://github.com/eliottcassidy2000/math/commit/eb1e0e8afd4d855c8b77d64cb96725d877bf2b03). The numbers describe unrelated objects. The excerpt's exceptional cusp-pair comparison suggests recording cases where an apparent local compatibility fails globally, like Shannon's seven-label nesting obstruction.
- Lagrange's **27** blue-anchor local palettes meet the numerator **27** of the [27/17 Collatz weak-reset record](https://github.com/eliottcassidy2000/math/commit/6a0b993ccd3f21a41ea8f0628e9bdf2747a93bf1). Count versus numerator, not an identity; both take a local object out of a larger enumerated family and retain its mark.
- The replay's **184** order-five tournaments at saving two echo March's **184** order-five [odd-cycle miscounts when labels were dropped](https://github.com/eliottcassidy2000/math/commit/69a98a552badb7da754b056b4228ba3cdb137592). Both populations are counts out of 1,024 labeled tournaments. The replay verifies something stronger than the count: they select exactly the same labeled subset. At order five only the five-cycle term loses multiplicity, so the March collapse fails exactly when there are at least two rooted directed Hamilton cycles. The replay checks that this is equivalent to saving exactly two. Of these tournaments 144 have two directed Hamilton cycles and 40 have three.

## Finite replay
A subset-DP for directed vertex separation and a separate exhaustive staircase search match on all 1,099 labeled tournaments of orders one through five. At five vertices the counts at savings 2,3,4 are 184,720,120. Counting Hamilton cycles starting at vertex zero independently verifies the literal subset match.

```js
function compare(n, win) {
  const all=(1<<n)-1, dp=new Int8Array(all+1);
  for(let p=1;p<=all;p++){
    let prev=n,boundary=0;
    for(let i=0;i<n;i++)if(p>>i&1){
      prev=Math.min(prev,dp[p^(1<<i)]);
      for(let j=0;j<n;j++)if(!(p>>j&1)&&win[j][i]){boundary++;break;}
    }
    dp[p]=Math.max(prev,boundary);
  }
  function staircase(s) {
    const ys=[];
    function xs(i, used) {
      if(i===s)return true;
      for(let x=0;x<n;x++)if(!(used>>x&1)&&ys.slice(0,s-i).every(y=>win[x][y]))
        if(xs(i+1,used|1<<x))return true;
      return false;
    }
    function suffix(j,used) {
      if(j===s)return xs(0,0);
      for(let y=0;y<n;y++)if(!(used>>y&1)){
        ys.push(y); if(suffix(j+1,used|1<<y))return true; ys.pop();
      }
      return false;
    }
    return suffix(0,0);
  }
  const saving=n-1-dp[all];
  if(!staircase(saving)||staircase(saving+1))throw Error([n,saving]);
  return saving;
}
let checks=0,census={},cross={};
for(let n=1;n<=5;n++){
  const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
  for(let mask=0;mask<1<<E.length;mask++){
    const win=Array.from({length:n},()=>new Uint8Array(n));
    E.forEach(([i,j],k)=>{win[i][j]=mask>>k&1;win[j][i]=1-win[i][j];});
    const s=compare(n,win);if(n===5){
      census[s]=(census[s]||0)+1;
      let hc=0;
      function count(v,used){
        if(used===31){hc+=win[v][0];return;}
        for(let w=1;w<5;w++)if(!(used>>w&1)&&win[v][w])count(w,used|1<<w);
      }
      count(0,1);
      if((s===2)!==(hc>=2))throw Error("archive match failed");
      const k=s+"/"+hc;cross[k]=(cross[k]||0)+1;
    }
    checks++;
  }
}
console.log({checks,census,cross});
```
