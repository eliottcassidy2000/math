# Exact two-debt Rule 90 path counts: a second binary-tail statistic
2026-12-22. Independent extension of the peer zero/one-debt formulas and the recent joint entropy results. This is a geometric path count; neither prime adjacency nor numerical height selection is inferred.

A path has N north/east steps from (0,0); debt is the number of visited noninitial cells (a,b) with a&b nonzero. Denote exact counts for 0,1,2 debt by A,B,C. For N≥1 write s=popcount(N), L=2^{v2(N)}. Then A=2^s and B=A(L+s−2). The new exact formula is:

* If L≥2, C/A = L(log2 L−1)+(s−1)(L+1)+s(s−1)/2.
* If N=1, C=0.
* If L=1 and s≥2, let K be the second-lowest occupied power of two. Put f(2)=0 and f(K)=K−1 for K≥4. Then C/A=f(K)+s(s−1)/2−1+2(s−2).

In particular at N=2^j, j≥1, C=2N(j−1). At N=2^j−1, j≥2, C=2^j[j(j−1)/2+2j−5]. Unlike one debt, two debts detect the *second* trailing occupied bit when N is odd.

## Cut proof
At H=2^h, h≥1, only the two axes are active. A debt-free path to H−1 is unique at each endpoint: splitting at the top power of two forces an axis and recursing gives the binary-decreasing run word (the Mersenne row contains all H endpoints). For all N=H+n, 0<n<H, a path on an axis at time H had no debt, and the suffix is an exact translated copy. This yields 2C(n).

At N=H, every one-debt path to H−1 has two final steps, both inactive (it cannot be on an axis). Thus C(H)=2B(H−1)=2H(h−1). Similarly B(H)=2(H−1), including H=2. A one-debt path crossing H with positive coordinates must rejoin at H+1 if the path is longer. The only possibilities are (H−1,1) followed by (H,1), and reflections. There are precisely two eligible prefixes per side, with vertical step at x=H−2 or H−1. For suffix length n≥1 symmetry gives half A(n) zero-debt tails with first step north. Consequently B(H+n)=2B(n)+2A(n); together with A(H+n)=2A(n) this proves the peer formulas.

For C, first suppose n≥2 (thus H≥4). Partition mixed paths at H by the timing of the first subsequent active site. It must be at H+1 or H+2 since three consecutive inactive sites are unaffordable.

1. Return at H+1, with one debt used through H: two prefixes per side, then a translated length-n path with exactly one debt and first step north. This gives 2B(n).
2. Return at H+1, with two debts used through H: again two prefixes per side, vertical step at x=H−4 or H−3 (there are exactly two odd abscissae at height one). The suffix is otherwise zero debt, giving 2A(n).
3. Return at H+2: it must be (H,2) or reflection. The predecessor is (H−1,2); the other parent (H,1) would have returned early. At time H, the two options are (H−1,1) and (H−2,2), each with exactly two zero-debt prefixes through H−1, by the Mersenne uniqueness. Thus four prefixes per side. The translated length-n zero-debt path must begin with two north steps; exactly half such paths do, since step 2 is forced to agree with step 1. Contribution 4A(n).

All suffix identifications are exact because n<H and the high H bit does not affect intersections with the other, smaller coordinate. Thus
C(H+n)=2C(n)+2B(n)+6A(n), 2≤n<H.

For n=1 and H≥4, a one-debt prefix at H can take either next step, giving debt two except the four active returns. There are precisely four two-debt prefixes with an active return at H+1. These cancel the subtraction; C(H+1)=2B(H)=4(H−1). H=2 gives C(3)=0 by direct enumeration. C(1)=0. Dividing by A, stripping the largest bits and summing B(n)/A(n)+3 gives the stated formulas. No heuristic asymptotics are used.

## Exact replay
The following recurrence was evaluated with BigInt through all N=1..1024, comparing all three closed formulas, no failures:
```js
let prev=[[1n,0n,0n]];
for(let n=1;n<=1024;n++){
 const row=Array.from({length:n+1},(_,a)=>{
  const h=+(!!(a&(n-a)));
  return [0,1,2].map(k=>k<h?0n:
    (prev[a]?.[k-h]??0n)+(prev[a-1]?.[k-h]??0n));
 });
 const got=[0,1,2].map(k=>row.reduce((u,v)=>u+v[k],0n));
 const s=n.toString(2).replace(/0/g,"").length,L=n&-n;
 const A=1n<<BigInt(s),B=A*BigInt(L+s-2);
 let C=0n;
 if(L>=2) C=A*BigInt(L*(Math.log2(L)-1)+(s-1)*(L+1)+s*(s-1)/2);
 else if(s>=2){const K=(n-1)&-(n-1);
  C=A*BigInt((K===2?0:K-1)+s*(s-1)/2-1+2*(s-2));}
 if(got.some((v,k)=>v!==[A,B,C][k]))throw Error(n);
 prev=row;
}
```

## Archived mechanisms (distinct)
- July GMC localization / primitive balanced charge atoms, [THM-1770](https://github.com/eliottcassidy2000/math/commit/ea527990b8322a229b4172e00a4cfc023ce7ab9f): isolate by first-return order before summing composite terms. Here the adjacent first-return classes H+1,H+2 are disjoint, not a claim about the Gaussian-moment conjecture.
- November [honeycomb dyadic ray and finite signed-binary wire layouts](https://github.com/eliottcassidy2000/math/commit/e789f8ca6f4831a2bc9ae3e35fe97b5d88c921e4): distinguish a named geometric port from its arithmetic label. Here the two axes are the exact ports; a mixed cell at time H is not interchangeable with a return.
- October [observable Hankel clock staircase and shift-stable quotient](https://github.com/eliottcassidy2000/math/commit/951dfeafe94865ebd360e40e97136a863d07bc86): a finite register is justified only after proving its transition closure. A,B,C close under binary stripping with the two exceptional tails n=0,1. More debt requires a larger boundary-state register; numerical Gilbreath heights are not contained in it.
