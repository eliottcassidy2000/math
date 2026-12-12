# Peak cores bound all tile-anchor differences without a disjointness coloring

Let \(A\subset\mathbb N\) have ordered sum cap R. Let P be a finite pattern normalized to have minimum 0, and let \(B=\{b:b+P\subseteq A\}\) be **all** its anchors, possibly with arbitrarily overlapping tiles. Choose an internal peak u of P and put \(Q=P\cap(u-P)\), \(r=|Q|\), \(S=Q-Q\). Assume \(4r>R\). The fixed-tile quarter threshold was established [by Nemenyi using disjoint colors](https://github.com/eliottcassidy2000/math/commit/237b07cf9a1ec3f5dc12534c2ad21d2d39cc3bfb), extending [Euler's original tile transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1797039498827309). The new conclusion directly constrains the original anchor set, depending only on its peak core and not on the differences of the entire tile.

For \(t>0\) let \(X_t=B\cap(B-t)\). Whenever \(2|Q\cup(Q+t)|>R\), every \(x\in X_t\) satisfies
\[
X_t\subseteq x+ \bigl(S\cup(t+S)\cup(-t+S)\bigr).
\]
In particular \(r_{B-B}(t)\le3|S|\) for all \(t\notin S\), and also for some \(t\in S\): precisely the sufficient overlap condition is \(|Q\cap(Q+t)|<2r-R/2\). The cap itself describes the complete difference set of \(X_t\), not just its size. No colors or chosen packing are involved.

**Proof.** For \(x,y\in X_t\), the four translates \(x+Q,x+t+Q,y+Q,y+t+Q\) all supply possible first summands for the *same* sum \(x+y+t+u\): reflection about that sum interchanges the first with the fourth and the second with the third because \(Q=u-Q\). The two clusters \(x+(Q\cup(Q+t))\) and \(y+(Q\cup(Q+t))\) cannot be disjoint, or there would be \(2|Q\cup(Q+t)|>R\) distinct first summands. Their intersection gives exactly the inclusion claimed.

This condition counts members of \(S\) with small enough overlap too. For example, for an interval core of length r with \(R=4r-1\), only displacement sizes at least r are forced by this criterion; when \(R=3r\) even some displacements shorter than r contribute. The strict quarter threshold is needed for this kind of restriction: use the no-carry product of a cap-four anchor set and an interval of length r, giving cap exactly 4r. [Nemenyi's anchor examples](https://github.com/eliottcassidy2000/math/commit/237b07cf9a1ec3f5dc12534c2ad21d2d39cc3bfb) have an arbitrarily repeated difference at this boundary.

## Squared prefix law directly for the overlapping anchors

Set \(s=|S|\). For \(H=2^J\), the number \(X=|B\cap[1,H^2]|\) satisfies \(\binom X2\le 3sH^2+sX\) by separating the at most s exceptional positive differences. Thus \(X=O(s+\sqrt{s}H)\). If \(H\ge\sqrt{s}\), partition the interval into aligned H-boxes. The within-box pair count is at most \(3sH+sX=O(s^{3/2}H)\). The sum of squared box counts satisfies the same estimate. For each dyadic annulus with index \(J<j\le2J\), Cauchy over its \(2^{j-1}/H\) boxes now bounds its squared population divided by \(2^j\) by its own box-square sum divided by \(2H\). Summing over the annuli gives \(O(s^{3/2})\). If \(H<\sqrt{s}\), the trivial normalized squared annulus counts sum to at most \(2H^2=O(s)\).

Repeat with \(H_0=2^{\lfloor J/2\rfloor}\) on the lower annuli through \(2^J\) (at most twice \(H_0^2\)); all estimates hold at this constant-factor enlargement. Passage from annuli to prefixes is convolution with the summable kernel \(2^{-j/2}\) on nonnegative indices, as in the [squared-prefix law](https://github.com/eliottcassidy2000/math/commit/4605814cb455a989cf22d53ed61c9aeecce95e6f). The earliest prefix below \(H_0\) contributes \(O(1)\) to the squared-normalized sum on \([J,2J]\) by its trivial population bound \(H_0\). Hence
\[
\sum_{j=J}^{2J}\frac{|B\cap[1,2^j]|^2}{2^j}\ll s^{3/2}.
\]
The constant depends only on the peak-core size, since \(s\le r(r-1)+1\), not on the diameter or cardinality of P. For a bank of recurring patterns, if an \(\eta_j\)-fraction of A's prefix is covered by tiles of one winning pattern \(P_i\) contained in that prefix, its anchor population is at least \(\eta_j |A\cap[1,2^j]|/|P_i|\); charge the squared prefix contribution to that pattern. This is a restricted obstruction, not evidence that an arbitrary candidate for Erdős #40 must have a winning tile pattern.

## Exact replay

```js
function spectral(A){
 const r=new Map;
 for(const a of A)for(const b of A)r.set(a+b,1+(r.get(a+b)||0));
 return r;
}
let checks=0,exceptional=0,sharp=0;
for(let mask=1;mask<2048;mask++){
 const A=Array.from({length:11},(_,j)=>j+1).filter((_,j)=>mask>>j&1),set=new Set(A),R=Math.max(...spectral(A).values());
 for(let b=0;b<32;b++){
  const P=[0,...Array.from({length:5},(_,j)=>j+1).filter((_,j)=>b>>j&1)];
  const rs=spectral(P),q=Math.max(...rs.values());
  if(4*q<=R)continue;
  const u=[...rs].find(([_,v])=>v===q)[0],Q=P.filter(x=>P.includes(u-x)),S=new Set(Q.flatMap(x=>Q.map(y=>x-y)));
  const B=A.filter(x=>P.every(p=>set.has(x+p)));
  for(let t=1;t<11;t++){
   if(2*(2*q-Q.filter(x=>Q.includes(x+t)).length)<=R)continue;
   const X=B.filter(x=>B.includes(x+t));
   if(X.length>3*S.size)throw Error("outside bound");
   for(const x of X)for(const y of X)if(!S.has(y-x)&&!S.has(y-x-t)&&!S.has(y-x+t))throw Error("outside ledger");
   checks++;if(S.has(t))exceptional++;
  }
 }
}
for(let k=1;k<=24;k++){
 const P=Array.from({length:k},(_,i)=>i),D=2*k+1,B=[0,1,3,4].map(a=>1+D*a),A=B.flatMap(x=>P.map(p=>x+p));
 if(Math.max(...spectral(A).values())!==4*k||Math.max(...spectral(B).values())!==4)throw Error("boundary");
 sharp++;
}
return {checks,exceptional,sharp};
```

Archive cues: [quarter traces and tile seams](https://github.com/eliottcassidy2000/math/commit/e6c9d86440ad1da2721b86188f4c6a06225776e5) suggested retaining the peak overlap instead of a full tile; [dyadic Smith double](https://github.com/eliottcassidy2000/math/commit/56d95e38ac45a45c7aa667381d6cbb45bcb11728) suggested preserving the small exceptional directions explicitly; [signed double motif contrasts](https://github.com/eliottcassidy2000/math/commit/4ce61f2e4a91d20fee5d808a1644c75898146347) suggested checking the actual local coincidence before aggregating an invariant. None of these results is used as an external lemma.
