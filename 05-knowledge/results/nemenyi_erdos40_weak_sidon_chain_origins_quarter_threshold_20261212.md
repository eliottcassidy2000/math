# Weak Sidon origins lower the Erdős #40 chain threshold from R/3 to R/4

Suppose \(A\) has at most \(R\) ordered representations of each sum. In the [winning-shift logarithmic scale bound](https://github.com/eliottcassidy2000/math/commit/4605814cb455a989cf22d53ed61c9aeecce95e6f), it is enough that the occupied chains have length at least \(\ell=\lfloor R/4\rfloor+1\), rather than \(\lfloor R/3\rfloor+1\). Their origins can admit an off-diagonal-versus-diagonal collision, but their positive difference multiplicities are at most two, which is all the prefix proof needs. The strict \(R/4\) threshold is sharp for obtaining a bounded difference cap from the ordered-sum cap in this way.

This is an exclusion of chain-rich candidate sets for [Erdős #40](https://www.erdosproblems.com/40), not a proof of the full representation conjecture. It also improves [Euler's fixed-tile transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1797039498827309) from one-third to one-quarter.

## Decompose the cap through disjoint tiles

For a fixed nonzero step \(t\), let \(S_\ell\) be the starts of maximal \(t\)-chains of length at least \(\ell\). For each ordered representation \(b+b'=s\) by starts, the original set gets \(\ell\) ordered representations of \(s+(\ell-1)t\) from the first \(\ell\) points of the two chains. These contributions are disjoint for different ordered start pairs, including when the two starts are equal, since a point belongs to a unique chain. Consequently
\[
   \max_s r_{S_\ell+S_\ell}(s)\le \lfloor R/\ell\rfloor .
\]
If \(\ell>R/4\), two distinct unordered off-diagonal representations would cost four ordered ones, which is impossible. Such a set has at most two representations of any positive difference: two disjoint directed pairs of equal difference would give two off-diagonal representations of the same sum. If three pairs all shared endpoints pairwise, the graph of the fixed step (a union of paths) would have three distinct edges each meeting the other two, which is impossible. Thus two overlapping difference pairs are the only exception to the ordinary Sidon test.

More generally, for a finite pattern \(P\) with internal ordered sum multiplicity \(r_P\), any family of disjoint \(P\)-translates inside \(A\) has anchor set with ordered sum multiplicity at most \(\lfloor R/r_P\rfloor\): use the same maximally represented internal sum for each ordered anchor pair. So \(r_P>R/4\) is enough for the weak Sidon conclusion in each disjoint tile color. Coloring the overlap graph of all translates by at most \(|P-P|\) colors gives such disjoint families, as in Euler's construction.

## Logarithmic window with difference cap two

If a set \(S\) has positive difference multiplicity at most two, put aligned boxes of length \(H=2^J\) in \([1,H^2]\). There are at most \(2(H-1)\) unordered close pairs within boxes. Also \(|S\cap[1,H^2]|\ll H\) by the global difference count. The sum of squared box occupancies is therefore \(O(H)\). Applying Cauchy on each aligned dyadic annulus gives a bounded sum of squared normalized annulus populations from \(J+1\) through \(2J\). Applying the same argument with box size \(2^{\lfloor J/2\rfloor}\) up through \(2^J\), and convolving with the summable kernel \(2^{-r/2}\), gives
\[
    \sum_{j=J}^{2J} 2^{-j}|S\cap[1,2^j]|^2\ll1 .
\]
The prefix before \(2^{\lfloor J/2\rfloor}\) contributes only \(O(2^{-J/2})\), by the direct difference count. This reproduces the prior proof with a factor two in the difference cap rather than by requiring ordinary Sidon origins.

At each good prefix, suppose an \(\eta_j\) fraction of its marks lies in such long chains of one winning shift chosen from a bank of \(K\) shifts. A chain has at most \(R\) points, and the start of its global chain lies in the prefix. Charge that scale to its winning shift to get the same
\(\sum_{\text{good }j}\eta_j^2|A\cap[1,2^j]|^2/2^j\ll R^2K\)
at the lower length threshold. In particular fixed \(\eta\) and a finite bank force density zero of good dyadic scales in \([J,2J]\) if \(|A\cap[1,N]|\gg\sqrt N/g(N)\) and \(g=o(\sqrt{\log N})\). For \(R\ge4\), the same holds when the winning shift at a scale satisfies \(\delta(t)\le(1-\eta)/\lfloor R/4\rfloor\) in that prefix: the short chains can cover at most \(\lfloor R/4\rfloor |A_j|\delta(t)\) points.

## Sharp threshold example

For any \(h\ge2\) use anchors \(S=\bigcup_{i=0}^{h-1}(4\cdot3^i+\{0,1\})\). The unordered sums of the big starts \(4\cdot3^i\) are unique by ternary digits, so \(S\) has ordered sum cap exactly four, but its difference 1 occurs \(h\) times. Inflate each anchor into an \(\ell\)-term chain with one common step \(d>2\max S\). Residues modulo \(d\) identify the anchor sum uniquely; along the middle slice each anchor-pair representation is multiplied by \(\ell\). The ordered sum cap is exactly \(4\ell\), and the maximal \(\ell\)-chain origins are exactly \(S\). Thus equality \(\ell=R/4\) cannot guarantee even a constant difference cap as the number of chains grows.

## Exact replay (Node.js)

```js
const cap=A=>{
 const D=new Map();let R=0;
 for(const a of A)for(const b of A){const s=a+b,r=(D.get(s)||0)+1;D.set(s,r);R=Math.max(R,r);}
 return R;
};
const starts=(A,t,l)=>{
 const S=new Set(A);
 return A.filter(x=>!S.has(x-t)&&Array.from({length:l},(_,j)=>x+j*t).every(y=>S.has(y)));
};
let checks=0;
for(let z=1;z<1<<12;z++){
 const A=Array.from({length:12},(_,i)=>i+1).filter(x=>z>>(x-1)&1),R=cap(A);
 for(let t=1;t<=12;t++)for(let l=1;l<=R;l++){
  const S=starts(A,t,l);
  if(cap(S)*l>R)throw Error("chain transfer");
  if(l>R/4){
   const D=new Map();
   for(let i=0;i<S.length;i++)for(let j=0;j<i;j++){
    const d=S[i]-S[j],m=(D.get(d)||0)+1;D.set(d,m);
    if(m>2)throw Error("difference cap");
   }
  }
  checks++;
 }
}
for(let l=1;l<=64;l++){
 const A=[1,2,4,5].flatMap(x=>Array.from({length:l},(_,j)=>x+16*j));
 if(cap(A)!==4*l||cap(starts(A,16,l))!==4)throw Error("sharpness");
}

for(let j=3;j<=6;j++)for(let l=1;l<=16;l++){
 const S=Array.from({length:j},(_,i)=>4*3**i).flatMap(a=>[a,a+1]);
 const d=4*Math.max(...S)+1,A=S.flatMap(a=>Array.from({length:l},(_,i)=>a+i*d));
 if(cap(A)!==4*l||starts(A,d,l).length!==2*j||S.filter(x=>S.includes(x+1)).length!==j)throw Error("many differences");
}
console.log({checks,sharp:128});
```
