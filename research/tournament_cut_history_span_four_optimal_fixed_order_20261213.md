# Optimal fixed span-four order for the tournament cut-history read

This continues [Hardy's sharp span-three result](https://github.com/eliottcassidy2000/math/commit/b87530b85540163b90d537ecfbeec5e76563a51f) and the [all-span read and inverse](https://github.com/eliottcassidy2000/math/commit/e13b463df71e9b7fc92f54c2990998b36e102174). Complete shorter spans before the current span. Skip a chord iff all the cuts it crosses have already seen both bits. Optimize over the fixed permutations of chord starts within span four, not bit-adaptive orders.

**Result.** Process starts in passes of residues \(0,1,2,3\) modulo four. The sharp asymptotic span-four cost within this policy class is \(25409/262144\) queries per spine vertex. Left-to-right costs \(845/8192\). Together with Hardy's span-three order, and leaving the longer spans left-to-right, this gives an exact-history read of \(1.674585216075853\ldots n+O(1)\) queries on uniform physical lines.

For a chord starting at zero, only the earlier span-four starts at offsets \((-3,-2,-1,1,2,3)\) can affect its four cuts. Let a 6-bit mask say which are earlier. For each cut build a bank of all shorter chords crossing it, plus earlier neighbors that cross it. The query event is that at least one bank is monochromatic. If selected banks have \(c\) overlap components and \(u\) distinct chords, their intersection probability is \(2^{c-u}\). Inclusion–exclusion yields the following integer numerators on denominator \(2^{17}\), in mask order.

```
26240, 23360, 20288, 18848, 17216, 15776, 14240, 13520, 17216, 13728, 12192, 10448, 10656, 8912, 8144, 7272, 20288, 17312, 13728, 12240, 12192, 10704, 8912, 8168, 14240, 10704, 8912, 7144, 8144, 6376, 5480, 4596, 23360, 20384, 17312, 15824, 13728, 12240, 10704, 9960, 15776, 12240, 10704, 8936, 8912, 7144, 6376, 5492, 18848, 15824, 12240, 10728, 10448, 8936, 7144, 6388, 13520, 9960, 8168, 6388, 7272, 5492, 4596, 3706
```

In residue order 0,1,2,3, the masks are \(0,36,54,63\), with numerators \(26240,13728,7144,3706\), respectively. Their average gives the upper bound.

For the lower bound, take the 720 permutations of relative ranks of a six-position window as states. Insert the next position at each of seven ranks, compute the six-bit precedence mask of the center in this seven-position window, then discard the leftmost rank. For a transition with numerator \(w\), give it weight \(2w-25409\). The accompanying code certifies a feasible integral potential on all 5040 transitions. Summing the inequalities along the state path of any fixed order gives a telescoping constant independent of \(n\), hence the same asymptotic lower bound. All claimed optimality is for span four alone under these rules, independent of what fixed order is used on other spans, since each completed span has the same final cut history in every order.

```js
const W=[26240,23360,20288,18848,17216,15776,14240,13520,17216,13728,12192,10448,10656,8912,8144,7272,20288,17312,13728,12240,12192,10704,8912,8168,14240,10704,8912,7144,8144,6376,5480,4596,23360,20384,17312,15824,13728,12240,10704,9960,15776,12240,10704,8936,8912,7144,6376,5492,18848,15824,12240,10728,10448,8936,7144,6388,13520,9960,8168,6388,7272,5492,4596,3706];
const O=[-3,-2,-1,1,2,3];
const S=[];
function perm(p,a) {
  if(!a.length) S.push(p);
  else for(let i=0;i<a.length;i++) perm([...p,a[i]],a.filter((_,j)=>i!==j));
}
perm([], [0,1,2,3,4,5]);
const id=new Map(S.map((p,i)=>[p.join(),i]));
const E=[];
for(let u=0;u<S.length;u++) for(let r=0;r<=6;r++) {
  const p=S[u].map(x=>x+Number(x>=r)); p.push(r);
  const k=p[0], v=id.get(p.slice(1).map(x=>x-Number(x>k)).join());
  let m=0; O.forEach((o,j)=>{if(p[3+o]<p[3]) m|=1<<j;});
  E.push([u,v,2*W[m]-25409]);
}
const d=Array(S.length).fill(0);
for(let pass=0;pass<2;pass++) for(const [u,v,w] of E)
  d[v]=Math.min(d[v],d[u]+w);
if(E.length!==5040 || !E.every(([u,v,w])=>d[v]<=d[u]+w))
  throw Error("invalid potential");

```
