# The carried Smith staircase at a prime-divisible block power

Following the ordinary Chapter 15 replay of [Hardy](https://github.com/eliottcassidy2000/math/blob/ce4e5296a8165408a14c839f8c5c2974bf5be06a/research/hardy-bsd-ordinary-kernel-stack-good-prime-replay.md), the [three-jet minor calculation](https://github.com/eliottcassidy2000/math/blob/5803af143744ae99b2e47ce8423b4681d5ade3e2/research/weil-bsd-ordinary-three-jet-block-all-precision-smith.md), [Gauss's short-jet cutoff](https://github.com/eliottcassidy2000/math/blob/102209c66879d141b477551b68a8a43222052e68/research/gauss-bsd-ordinary-short-jet-exact-intrinsic-cutoff.md), and the [ramified jet clock](https://github.com/eliottcassidy2000/abstract-structures/blob/ba367cdfaf155b3b85f55986ca11b5d6257b9c52/abstract-concepts/bsd-ordinary-block-ramified-jet-clocks.md), there is a full all-precision formula beyond the carry-free range.

**Theorem.** Over Z_q for prime q, let t<=q, and let m>0 be divisible by q, with a=v_q(m). Multiplication by (q+g)^m on the t jets Z_q[g]/g^t has r-th determinantal valuation
[
 S_r=rm-F_r,quad F_r=max_{0\le b\le\min(r,t-r)}b(t-b-a),\quad 0\le r\le t.
]
The individual Smith exponents are m+F_(r-1)-F_r. In particular the spectrum is symmetric about m, its smallest exponent is m-max(0,t-1-a), and if a>=t-1 the entire spectrum is flat at m. The surviving intrinsic length modulo q^D is the sum of (D-s_i)_+ over these exponents. With g=u^e times a unit that can be removed by a local coordinate, apply the formula to each residue packet independently, as in the ramified jet clock.

At q=t=5 the 5,25,125,625 block powers give respectively
    (2,4,5,6,8)
    (23,25,25,25,27)
    (124,125,125,125,126)
    (625,625,625,625,625).
So the four-phase 5^4 threshold literally flattens a five-jet Smith spectrum, while three lower powers retain progressively fewer exceptional directions. The q=t=3 and q=5,t=3 cases recover the analogous short spectra; in particular (4,5,6) at q=5,m=5,t=3.

## Proof: compress the matching, not the entries

The matrix is lower triangular; the diagonal entries are q^m and for 1<=d=i-j<t the entry is q^(m-d) binomial(m,d). Because d<q, numerator m(m-1)...(m-d+1) has exactly one q-divisible factor, m, while the denominator d! is a unit. Thus the strict lower entry has valuation m-d+a.

Choose an r-row, r-column minor. A nonzero determinant term matches columns to rows by a weakly increasing-index edge (row >= column); the offdiagonal edges form disjoint strictly increasing directed paths, since every vertex has at most one incoming and one outgoing edge. Let b be the number of nontrivial paths and c the total number of strict edges. Then c>=b. There are exactly b column-only and b row-only vertices, giving b<=min(r,t-r). The sum of displacements d telescopes along each path to end-start. Across b distinct starts and ends the largest possible sum is b(t-b) by choosing the first b and last b indices. Therefore every nonzero determinant term has valuation
   rm - sum d + a c >= rm-b(t-b-a) >= rm-F_r.
Cancellation can raise but not lower this bound.

For sharpness choose a maximizing b, take the first b columns, last b rows, and the same r-b middle indices on each side. Such middle indices exist because b<=t-r. Every determinant term has the same displacement sum b(t-b). Those with exactly b strict edges fix every selected middle index and match the initial b to final b. Their determinant sum has valuation rm-b(t-b)+ab, as follows: the bottom-left b-square binomial matrix has determinant
[
 \prod_{i=0}^{b-1}\frac{(m+i)!i!}{(m-(t-b)+i)!(t-b+i)!}.
]
This is the standard corner determinant in Weil's note, from adjacent-minor condensation. For each i, the falling factorial numerator interval of length t-b contains m exactly once (since i<b<=t-b), and all its other integers lie at distance <t<=q from m. Denominator factorials are q-units (t-b+i<=t-1). Each factor contributes exactly a. All other terms have strictly more than b offdiagonal edges and at least a additional valuation; they cannot cancel the leading sum. b=0 uses a principal triangular minor. This proves equality, and successive differences prove the spectrum.

The maximizer is attained at the integer(s) nearest (t-a)/2 clamped to [0,min(r,t-r)] (or zero when t<=a). Thus the whole finite spectrum is explicitly computable with no jet enumeration. Since F_(t-r)=F_r, the complementary exponents sum to 2m. This is not the carry-free spectrum: the divisibility of the block power adds a fixed toll to each displaced path, and the optimum can move inside the corner bank rather than using the full corner.

## Three archived structural connections

* [Ferrers exact boundary matching and polygonal parity correction](https://github.com/eliottcassidy2000/math/commit/79e1640e0a1cbc24024cef9c584c3aaf9472ec73): the choice of a corner versus a middle bank becomes a Ferrers endpoint matching. The new proof compresses the directed matching into its marked path endpoints and charges only those crossings.
* [Named-pair Paley-13 switch law inside the 27-clock](https://github.com/eliottcassidy2000/math/commit/a29e61270815a7a373fbfcefefbc2dfa3055aff8): counts of displaced vertices alone omit the pairing and path components. The proof explicitly keeps the path count b and the edge count c until their difference is nonnegative cost.
* [Mixed Smith spine from tournament counts](https://github.com/eliottcassidy2000/math/commit/31ed9fa5a74ace61ec732962e1b158db2512324e): a single determinant cannot tell that the low and high factors separate. Here the entire spectrum changes while the determinant valuation stays tm. The 5^4 threshold is an exact version of a phase depth erasing an internal carry, not a claim about the other golden quintic lattice.

## Replay

The following check exhausts all minors in 258 rank/parameter cases including the carried five-jet examples.

```js
const bin=(m,j)=>{if(j<0||j>m)return 0n;let v=1n;for(let s=1;s<=j;s++)v=v*BigInt(m-s+1)/BigInt(s);return v};
const val=(p,x)=>{if(x===0n)return Infinity;let z=0;while(x%p===0n){x/=p;z++}return z};
const ids=(n,r,i=0,P=[])=>r===0?[P]:Array.from({length:n-i-r+1},(_,j)=>j+i).flatMap(j=>ids(n,r-1,j+1,P.concat(j)));
const det=M=>M.length===0?1n:M[0].reduce((z,a,j)=>z+BigInt(j%2?-1:1)*a*det(M.slice(1).map(row=>row.filter((_,i)=>i!==j))),0n);
let nchecks=0;
for(let p of [2,3,5,7])for(let k=1;k<=Math.min(p,6);k++)for(let m of [p,2*p,3*p,p*p,2*p*p,p**3]){
 if(k>5&&m>50)continue;
 let q=BigInt(p),a=val(q,BigInt(m)),A=Array.from({length:k},(_,i)=>Array.from({length:k},(_,j)=>i<j?0n:bin(m,i-j)*q**BigInt(m-i+j)));
 for(let r=1;r<=k;r++){
  let best=Infinity;
  for(let rows of ids(k,r))for(let cols of ids(k,r))best=Math.min(best,val(q,det(rows.map(i=>cols.map(j=>A[i][j])))));
  let mx=Math.max(...Array.from({length:Math.min(r,k-r)+1},(_,b)=>b*(k-b-a)));
  if(best!==r*m-mx)throw Error("mismatch");
  nchecks++;
 }
}
if(nchecks!==258)throw Error("coverage");
```

This gives the exact ordinary intrinsic loss at every precision and can be summed over ramified named packets. It does not identify the actual mixed-family source, give its comparison theorem, or prove the manuscript's endpoint is saturated. The next useful extension is m not divisible by q: the binomial valuation changes at m mod q, and the path toll becomes a long-jump toll rather than a uniform strict-edge toll.
