# Every minimum Heisenberg comparison is attainable by a fiber product

The [65-product-orbit comparison](https://github.com/eliottcassidy2000/math/blob/72fe50a89ac13bd72063d65b3fe9b7183d65cf8f/research/lagrange-hodge-heisenberg-optimal-address-retention-frontier.md) gives the exact minimum number of pairs for each required number \(d\) of literal addresses. Requiring the comparison to be a **fiber product over a common equivariant quotient** does not increase that minimum for any of the 28 targets. This is an existence statement: some minimum is a fiber product, not that all minima have that form.

Maximizing quotient size and minimizing the span size are *not* always simultaneously attainable. For example, at \(d=2\) the minimum is 32 pairs; a minimum fiber product can have at most 22 quotient points. A 23-point quotient is possible but then at least 35 pairs are needed.

## The block rule

Each quotient orbit is fed by a nonempty subset \(A\) of the seven marginal orbits on the first side and a nonempty subset \(B\) on the second. Unions of such blocks partition the marginal orbit labels on each side. The orbit sizes, in order, are \(9,9,3,3,1,1,1\). For a block write \(w(A)\) for the sum of these sizes.

* A one-point quotient is always possible. It gives \(w(A)w(B)\) pairs and \(w(A\cap B)\) literal pairs.
* A three-point or a nine-point quotient is possible only if both subsets consist entirely of nine-point orbits. For a three-point quotient of any of the large orbits, the named group kernel is \(b=0\): in the shear chart this is the action on \(y/x\). Indeed the stabilizer projects onto the \(C\)-axis in the abelianization, so there is just one index-three overgroup. The two medium stabilizers are \(\{C=0\}\) and \(\{C+b=0\}\), neither the large-orbit kernel nor each other. Thus they can only enter one-point blocks. The three-point quotient realizes \(w(A\cap B)\) literal pairs by aligning the \(y/x\) coordinates.
* For a nine-point quotient, the explicit isomorphisms of the [comparison note](https://github.com/eliottcassidy2000/math/blob/72fe50a89ac13bd72063d65b3fe9b7183d65cf8f/research/lagrange-hodge-heisenberg-optimal-address-retention-frontier.md) give a common transitive G-set, including between the two different nonzero values of \(x\) after scaling \(y,z\) by the corresponding ratio of \(x\)'s. No literal pair can survive: for the same address \((x,y,z)\) with \(x\ne0\), the two named stabilizers are respectively \(b=0,\ A=-Cy/x\) and \(b=0,\ A=C(1-y/x)\). An equivariant bijection would make them equal, but they are not.

A block over an orbit of size \(q\) always contributes \(w(A)w(B)/q\) pairs, because a map onto a transitive set has equal fiber size at every point. The maximum literal count in all allowed blocks is attained by the choices described above, independently from block to block.

## Results and integer replay

The maximum quotient size is 23 for \(0\le d\le9\), 17 for \(10\le d\le18\), and 11 for \(19\le d\le27\). Requiring that maximum adds 3 pairs at \(d=2,6,11,15,20,24\), adds 2 at \(d=3,12,21\), and adds zero otherwise. The loss in quotient points if one instead insists on the fewest pairs is respectively one or two. In particular the two optimal objectives separate at exactly nine literal thresholds.

Run the script below. The first scalarization minimizes size then maximizes the quotient; the second does the reverse. The cost bounds \(q\le27\) and pair count \(\le729\) make the scalarizations exact. The independent arbitrary-relation lower bounds are those of the 65-product-orbit comparison, not assumed for the fiber-product family.

```js
const w=[9,9,3,3,1,1,1], W=28, S=128, I=1e9;
const cnt=Array(S).fill(0);
for(let a=1;a<S;a++) for(let j=0;j<7;j++) if(a>>j&1) cnt[a]+=w[j];
function solve(quotientFirst) {
  const dp=new Int32Array(S*S*W).fill(I); dp[0]=0;
  for(let A=1;A<S;A++) for(let B=1;B<S;B++) {
    const pos=(A*S+B)*W, first=A&-A;
    for(let a=A;a;a=(a-1)&A) if(a&first)
      for(let b=B;b;b=(b-1)&B) {
        const nxt=((A^a)*S+(B^b))*W;
        for(const q of ((a|b)&~3)===0?[1,3,9]:[1]) {
          const d=q===9?0:cnt[a&b], c=cnt[a]*cnt[b]/q;
          const z=quotientFirst?c-1024*q:32*c-q;
          for(let j=0;j<W-d;j++) if(dp[nxt+j]<I)
            dp[pos+j+d]=Math.min(dp[pos+j+d],dp[nxt+j]+z);
        }
      }
  }
  const best=[...dp.slice(-W)];
  for(let j=W-2;j>=0;j--) best[j]=Math.min(best[j],best[j+1]);
  return best.map(x=>{
    if(quotientFirst) { const q=Math.ceil(-x/1024); return [x+1024*q,q]; }
    const c=Math.ceil(x/32); return [c,c*32-x];
  });
}
const pair=solve(false), quot=solve(true);
const check=(a,b)=>{if(a.join()!==b.join())throw Error("frontier mismatch")};
const min=[31,31,32,33,35,35,36,39,39,39,49,50,51,53,53,54,57,57,57,67,68,69,71,71,72,75,75,75];
check(pair.map(([c])=>c),min);
check(quot.map(([,q])=>q),min.map((_,j)=>j<=9?23:j<=18?17:11));
check(quot.map(([c],j)=>c-min[j]),min.map((_,j)=>[2,6,11,15,20,24].includes(j)?3:[3,12,21].includes(j)?2:0));
check(quot.map(([,q],j)=>q-pair[j][1]),min.map((_,j)=>[2,6,11,15,20,24].includes(j)?1:[3,12,21].includes(j)?2:0));
```

This is a finite comparison of the same named ambient action on two coefficient charts, not an equality of geometric cycle images.
