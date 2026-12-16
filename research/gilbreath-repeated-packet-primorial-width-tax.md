# The exact primorial width tax for repeated prime packets

**PROVED, local with finite sharp thresholds.** The [two-packet seams](https://github.com/eliottcassidy2000/math/blob/c7183fb982050a4bc42f08ad53bb03a0403a266a/research/gilbreath-six-gap-packet-sharp-two-packet-seams.md) ask how close two copies of the six-gap prime packet can start. For r copies at one fixed half-stride D, the unavoidable primes in D eventually go all the way through r plus the full half-width, not merely through r. The extra width is invisible in the second difference row.

Let E be either six-gap template, or the [seven-gap extension at shift 6](https://github.com/eliottcassidy2000/math/blob/49047eee1ffcc9d08ab2d11e5bba5d6997f4388b/research/ramanujan-gilbreath-seventh-gap-exact-maxima-shifts-3-6.md). The allowed prime marks are the odd numbers s+2(e+jD), e in E and 0≤j<r. Take D>max(E)=M. For each r at or above the threshold below, **an odd prime divides every admissible stride D if and only if p≤r+M**.

| Template E | M | First threshold holding for all larger r | Last r with an exception | Exceptional p |
|---|---:|---:|---:|---:|
| shift 3, six gaps | 53 | 100 | 99 | 151 |
| shift 6, six gaps | 71 | 133 | 132 | 197 |
| shift 6, seven gaps | 77 | 154 | 153 | 227 |

This gives the product of all odd primes ≤r+M as a mandatory divisor, not as the minimum stride itself. As in the two-packet result, composite positions can be cleared simultaneously with fresh primes, but infinitely many prime realizations of any chosen finite admissible train remain conditional on Dickson.

## Dilation and a circle gap

If p does not divide D, multiply the marks by d=D⁻¹ mod p. The union of r-term intervals starting at dE fills the entire circle iff the largest positive cyclic gap g of dE is ≤r. Equivalently a nonzero D is possible modulo p iff the least circular width w of any nonzero dilation of E satisfies w≤p−r−1 (the width is p−g). If p divides D, E modulo p is unchanged and is admissible in all three cases. If p>r+M, D≡1 suffices, since the undilated marks lie in an interval of length r+M in cardinality. Consequently no such larger p is universally forced: require D≡1 at that prime and at every other nonforced odd prime up to r|E|, require D≡0 at the forced primes, and take D>M in the resulting CRT class. Every prime beyond r|E| is automatic. Parity is handled by taking s odd.

## Why the exceptional-prime search terminates

Here min(E)=0, max(E)=M, gcd(E)=1. Suppose dE fits in a circular interval of integer width w<M. Choose representatives y_e in a real interval [0,w] after an ordinary integer translation. Put u_e=y_e−y_0 and z=y_M−y_0. Then M u_e−e z vanishes modulo p. Its absolute value is at most Mw: when u_e and z have the same sign this follows from their magnitudes, and when they have opposite signs, |u_e|+|z|≤w. Thus for p>M(M−1) this equation holds over the integers. Since gcd(E)=1, the relation u_e=(z/M)e for all e forces z/M to be an integer. It is nonzero because z≡dM mod p. This contradicts |z|<M.

For p≤r no unit D can work regardless of E: one progression already covers p. For r<p≤r+M, every exception must have w<M and r≤p−w−1. Conversely each computed width w<M with p−w−1 positive exhibits a failure at r=p−w−1: p is in the proposed extended product but that unit stride works at p. Such a local exception extends to a globally admissible D by CRT, setting D≡0 at every other relevant odd prime, since E alone is admissible. Maximizing p−w−1 over these finitely many dilations therefore gives the exact final failure, not only a sufficient cutoff. Dilation by d and by −d have the same widths.

```js
function last(E){
const M=E.at(-1);let R={last:0},exceptions=0;
for(let p=3;p<=M*(M-1);p+=2){let prime=true;for(let q=3;q*q<=p;q+=2)if(p%q===0){prime=false;break}if(!prime)continue;
 for(let d=1;d<=(p-1)/2;d++){
  const T=E.map(e=>e*d%p).sort((a,b)=>a-b);
  let g=p-T.at(-1);for(let i=1;i<T.length;i++)g=Math.max(g,T[i]-T[i-1]);
  const w=p-g;
  if(w<M&&g>1){exceptions++;if(g-1>R.last)R={last:g-1,p,d,w,T};}
 }
}
return {...R,exceptions};
}
for (const [E,n,p] of [
 [[0,3,8,18,29,32,53],99,151],
 [[0,6,14,27,41,47,71],132,197],
 [[0,6,14,27,41,47,71,77],153,227]
]) {
 const v=last(E);
 if(v.last!==n||v.p!==p)throw Error('threshold');
 console.log(v);
}
```

Nothing here bounds gaps in arbitrary prime sequences. It prices one exact recurrence of a marked pattern and gives a concrete reason modularly compatible individual packets cannot be repeated at a modest constant stride.
