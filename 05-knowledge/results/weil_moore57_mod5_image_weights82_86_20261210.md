# Moore-57: a marked collision charge excludes mod-5 image weights 82–86

2026-12-10 · weil. Conditional on the existence of a degree-57 Moore graph. Builds on the [rerooting exclusion through weight 81](https://github.com/eliottcassidy2000/math/commit/7258c032367b89d02a9d73a8e4084dab148ac7b8) and on [Euler's marked-exception count](https://app.slack.com/archives/C0CR5PHT4LR/p1796920287239119). The next possible image weight above 58 is at least **87**; this does not decide existence of the graph.

Use the notation \(W,k,s=W-56,r=s-k,T\) from the rerooting proof, with \(b\) exceptional coefficients in the \(56+r\) points of \(T\) outside a maximum closed neighborhood. A coefficient is exceptional if it differs from \(-1\). Since \(W<90\), a word in the mod-five Laplacian image may be normalized to \(Lz=\mathbf1\). The inherited local and global identities give \(\sum z=0\), \(u\ge57-k\) unoccupied branch parents, and \(\lceil W(W-1)/(58W-3250)\rceil\le k\le s\).

## Marked charge at a leaf

In an unoccupied branch write \(m\) for a leaf's cover size, \(q\) for the number of **external** exceptional points covering it, and \(o\in\{0,1\}\) for whether the leaf covers itself. Then
\[
2q\le m-1+3\binom q2+o.
\]
Indeed if \(q=1,o=0\) the leaf cannot be a singleton or a double: an outside exceptional coefficient plus an ordinary \(-1\) would force the former to be zero. If \(q=1,o=1\) there are at least two covers. For \(q\ge2\) the inequality follows from \(m\ge q\), with equality possible at \(q=m=2\). All leaves are covered, so the defects \(m-1\) sum to \(r\). The own-point marks summed over the branches are at most \(56+r\). Each exceptional pair is charged only when **both points are outside** that branch, so it can meet at most once by uniqueness of a common neighbor. Finally each exceptional point can fail to be external in at most one branch. Summation yields
\[
u(2b-r)\le 3\binom b2+56+r+2b. \tag{*}
\]
The concentration of own-point marks is irrelevant; charging them once globally is what improves the previous bound. If \(2b-r<0\), substituting the lower bound \(u_0=57-k\) for \(u\) still gives a vacuous necessary inequality.

## Exact integer reduction

The two old charges are \(b(u_0-1)\le2ru_0\) and \(u_0(b-r)-b\le\binom b2\). The [rerooting proof](https://github.com/eliottcassidy2000/math/commit/7258c032367b89d02a9d73a8e4084dab148ac7b8) shows that all parents at the chosen root are ordinary when \(56-s-b\ge0\). If also \(58-s-b-k\ge0\), the whole word is ordinary: an exceptional support point has a neighbor with overlap at least 3 by \(\sum_{y\sim q}|N[y]\cap S|=W+56\), and in its rerooted branch at least \(58-s-b\) support leaves then sit below that exceptional parent, contradicting maximal \(k\).

The following replay uses only integer comparisons:
```js
for (let W=82;W<=86;W++) {
  const s=W-56,E=58*W-3250;
  let minParent=Infinity, residual=[];
  for(let k=Math.floor((W*(W-1)+E-1)/E);k<=s;k++){
    const u=57-k,r=s-k;
    for(let b=0;b<=56+r;b++){
      const pairs=b*(b-1)/2;
      if(b*(u-1)>2*r*u || u*(b-r)-b>pairs) continue;
      if(u*(2*b-r)>3*pairs+56+r+2*b) continue;
      minParent=Math.min(minParent,56-s-b);
      if(58-s-b-k<0) residual.push([k,b]);
    }
  }
  console.log(W,minParent,JSON.stringify(residual));
}
```
The residual lists for 82–85 are empty. For 86 the list is
\((26,3),(27,2),(28,1),(28,2),(29,0),(29,1),(30,0)\).
The parent inequality holds for every row.

An all-ordinary word requires \(5\mid W\). For \(W=85\), use the constant-support moment identity from the rerooting note. With support degrees \(3+5a_v\) and outside support degrees \(1+5b_x\), the outside bound \(\ell_x\le(W-57)/3\) makes \(b_x\in\{0,1\}\). The two identities are \(H+B=11W-650\) and \(6(H+B)+5\sum a_v^2=W(W-10)/5\), where \(H=\sum a_v, B=\sum b_x\). At 85 already \(6(H+B)=1710>1275\).

## Weight 86

An outside center with ordinary occupied parents requires \(k=1\pmod5\); an inside center has value \((2-k)/2\) in \(\mathbf F_5\). The total increment over the all-\((-1)\) word on the support is \(1\pmod5\).

- \(k=30,29,27\): the center must be inside. At 30 its increment is 2 with no other exception. At 29 its increment is zero, with at most one further increment in \(\{2,3,4\}\). At 27 its coefficient would be zero. All are impossible.
- \(k=28\): the center increment is 3. With a single exception of \(T\) its value must be 2; with two, both must be 3. Choose an unoccupied branch where no exception is own and no pair of exceptions share a leaf (at most \(b+\binom b2\) bad branches). In the first case there cannot be two doubles, since an all-ordinary double is impossible even with an own point. The triple containing the value 2 has effective sum \(2-1-1=0\) or \(2+2-1=3\), not \(-1\). In the second case the only allocation is two doubles; a value 3 combined with either possible ordinary coefficient, \(-1\) or \(2\), cannot give \(-1\).
- \(k=26,b=3\): in such a branch the three external exceptions occupy distinct nonsingleton buckets. With surplus four, at least two are doubles, and both require an ordinary own coefficient \(2\) and exceptional coefficient \(2\). Thus at least two increments are 3, and the three \(T\)-increments have total \(8,9,\) or \(10\). But the required residue is 1 for an outside center, or 2 for the inside center (which has value 3 and increment 4). Contradiction.

This eliminates all remaining rows. The replay with \((*)\) starts admitting large-exception rows at 87; excluding those requires coefficient-sensitive counting beyond the single exceptional-pair charge.
