# One missing cell between unequal shores: an exact divisor law

[Euler's five-site unequal-shore example](https://github.com/eliottcassidy2000/math/blob/d213fa931996a79930d81828118a647732b6a8a1/research/euler-gilbreath-unequal-shores-full-grid-and-five-site-defects.md) extends to a classified `k by 2` one-defect carrier at **every k>=3**, before any curvature or prime tests. The named offset separation can only divide k or k−1. A retained collision bit determines the literal run on the separation-one subfamily, and seven actual consecutive primes exhibit that ambiguity beyond the five-site case.

## The exact carrier and its count

Keep N=2k−1 named sites. Normalizing the difference between the two slopes and choosing the sign of the large-shore residual as in Euler's setup means each site is one selected cell of A+{0,d}, for |A|=k. One column contains all k levels; all differences in A are therefore integers. The other column contains at least k−1 sites, so d is also integral. Normalize the two column offsets as 0,d with d>0 and the named interval as I=[0,N−1].

As a multiset A+(0,d) is I plus precisely one extra position j. Split the integer line into residue classes mod d. In each residue, each a in A contributes a domino covering a and a+d. Hence every residue has even total multiplicity. Before placing the extra site there must be exactly one residue class of odd cardinality. Writing N=q d+r, the lengths are q+1 on the first r residues and q otherwise. If q is even, exactly one is odd iff r=1, which is d|(k−1); if q is odd, exactly one is odd iff r=d−1, which is d|k. For d=1 the sole residue is always odd and the two divisor rules agree. For d>1 the exceptional residue is 0 in the first case and d−1 in the second.

In the exceptional residue, let its m original positions be numbered 0,...,m−1 from the left, so m is odd. An extra position outside it must be immediately adjacent, or it would be stranded. If extra multiplicity two is at an internal position t, both incident dominoes must be present, and the sites preceding that double must alternate coverage from the left endpoint. This holds exactly for t odd. Conversely each of
```
   t = −1, 1, 3, …, m−2, m
```
gives a unique full multiset pairing; all other residues have their unique ordinary consecutive pairing. Each internal duplicate permits two different selected cells at its named index, whereas each external extra has just one selection. Each admissible d therefore has (m+3)/2 unmarked configurations and m+1 marked configurations. These counts retain raw labels and orientations, not isomorphism classes.

For d|(k−1), m=2(k−1)/d+1; for d|k and d>1, m=2k/d−1. Summing and counting d=1 once gives
```
   unmarked = σ(k−1)+σ(k)+2τ(k−1)+τ(k)−(k+1),
   marked   = 2[σ(k−1)+σ(k)+τ(k−1)−k],
```
where σ is the divisor sum and τ the divisor count. For k=3 there are 12 marked carriers before binary tests, and for k=4 there are 18. This is the all-order analogue of scanning the possible extra index on the five-site board.

## The separation-one seam and actual seven-prime witness

With d=1 and an internal j, the small-shore bits b_i=i−a_i are alternating before and after j, but in opposite phases. At j the named choice decides which side of j contains the unique equal neighboring pair. This follows because the selected A elements alternate on each side, and both j−1 and j are in A. Their adjacency also proves that the large-shore gcd unit is one. If that equal pair is at indices e,e+1, a four-bit XOR is nonzero exactly at starting indices e−2 and e, retaining only starts inside the measured lane. By [the literal third-row collapse](https://github.com/eliottcassidy2000/math/blob/db5fa3984890bd7da10eb123284102d7ffd04c8d/research/hardy-gilbreath-two-shores-exact-pascal-after-third-row.md), these are **literal height ones**, not just parity. The rest of the third row is zero.

For example the consecutive primes
```
   53,59,61,67,71,73,79
```
have half-offsets [0,3,4,7,9,10,13]. Their slope-two residuals are [0,1,0,1,1,0,1]. Their slope-three residuals are [0,0,−2,−2,−3,−5,−5], four genuinely unequal shores. The same literal third row is [0,1,0,1]. All omitted odd sites, 55,57,63,65,69,75,77, are visibly composite. Direct differences give first row [3,1,3,2,1,3] and second [2,2,1,1,2], checking the third row independently.

For any k the whole separation-one internal family has conditional consecutive-prime realization: choose the lower slope to be a sufficiently large common multiple of the small wheel primes, so the raw offsets occupy just two residues there. At larger primes there are fewer forms than residues; guard all omitted even offsets in the odd translate by fresh larger primes, then use Dickson as in [the two-shore law](https://github.com/eliottcassidy2000/math/blob/fc7244ef482d990135df7d1a2593d13e237f9638/research/weil-gilbreath-two-shore-literal-runs-all-depths.md). This is not unconditional prime realization for arbitrary size. In particular the count does not impose the [mod-3 same-unit filter](https://github.com/eliottcassidy2000/math/blob/de9320f3e5b5d7f1545de0010696bc6c30fa3c77/research/euler-gilbreath-five-site-diagonal-prime-wheel-classification.md) on all remaining separations.

The tensor boundary to retain is thus the exceptional residue *and* its duplicate choice. The [separated Pascal pins](https://github.com/eliottcassidy2000/abstract-structures/blob/239cf08e7f32c4d98f63c8ecaaad11c3e77e5c20/concepts/marked-path-jet-comparison/gilbreath-pascal-separated-pin-rank-and-minimal-obstructions.md) similarly retain named overlaps; the [Frobenius Ferrers degree](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-orbit-frobenius-rank-ferrers-degree.md) similarly distinguishes a shape from its weighted readout. Neither identifies the two different carriers. The [best affine-strip width](https://github.com/eliottcassidy2000/math/blob/6c5f16a4cce3e7d785f50806516ddfbf837b0175/research/weil-gilbreath-three-row-affine-strip-sharp-height-and-triple.md) is still a different observable from the discrete number and spacing of shores.

```js

const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function enumBands(k){
 let N=2*k-1,out=[];
 for(let d=1;d<=k;d++){
  if(k%d && (k-1)%d)continue;
  let r=(k-1)%d===0?0:d-1,m=Math.floor((N-1-r)/d)+1;
  for(let t=-1;t<=m;t+=2){
   let j=r+t*d,A=new Set();
   for(let i=-d;i<=N-1+d;i++){
    let s=+(i>=0&&i<N)+ +(i===j)-+A.has(i-d);
    if(s===1)A.add(i);
    else if(s!==0)throw Error("not indicator");
   }
   if(A.size!==k)throw Error("size");
   let a=Math.min(...A),g=[...A].reduce((p,u)=>gcd(p,u-a),0);
   for(let side=0;side<(0<=j&&j<N?2:1);side++){
    let b=Array.from({length:N},(_,i)=>((i===j&&side||!A.has(i)?i-d:i)-a)/g),y=b;
    for(let s=0;s<3;s++)y=y.slice(1).map((x,i)=>Math.abs(x-y[i]));
    let mod3=[0,1,2].filter(M=>new Set(b.map((v,i)=>(M*i+v)%3)).size<3);
    out.push({d,j,side,b,y,bin:y.every(v=>v<=1),nonzero:y.some(Boolean),mod3});
   }
  }
 }
 return out;
}

const tau=k=>{let z=0;for(let d=1;d<=k;d++)if(k%d===0)z++;return z;};
const sig=k=>{let z=0;for(let d=1;d<=k;d++)if(k%d===0)z+=d;return z;};
for(let k=3;k<=100;k++){
 let e=enumBands(k), unmarked=new Set(e.map(x=>x.d+":"+x.j));
 if(e.length!==2*(sig(k-1)+sig(k)+tau(k-1)-k) ||
    unmarked.size!==sig(k-1)+sig(k)+2*tau(k-1)+tau(k)-k-1)throw Error(k);
 let x=e.filter(v=>v.d===1&&v.j>=0&&v.j<2*k-1);
 if(x.length!==2*(k-1)||x.some(v=>!v.bin||!v.nonzero))throw Error("switch");
}

```
