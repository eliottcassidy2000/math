# Two consecutive multiplication-table overlaps reconstruct a signed Collatz step

The positive and negative signed rails are (T_\epsilon(n)=n/2) for even n and (3n+\epsilon) for odd n, on positive integers, with (\epsilon=\pm1). Give each vertex one outgoing arc and mark the arc out of n by its centered multiplication table. The two rails can use the **same physical modulus** (m(n)=4n-1), with signs retained only on the graph copies. This displays (3\to15\to7\to3) for the known plus cycle and (3\to7\to3) for the first minus cycle. To draw opposite congruence branches instead, use (4n+1) on the plus rail and (4n-1) on the minus rail. This changes the face labels, not the dynamics; the legacy labels 3, 7, 15 live in the first chart. Attach modulus 1 (one zero cell) as a common root of the *table atlas*, not an extra outgoing arc from a positive Collatz vertex. No uniqueness of the positive cycle is assumed.

## The exact overlap is a hyperbolic mask

For two charts with moduli (m\le M), a square with common coordinates ((i,j)\in[-h,h]^2\), (h=(m-1)/2), agrees precisely when (ij-r) is divisible by \(\operatorname{lcm}(m,M)\), where r is the centered residue modulo m. If that least common multiple exceeds (h^2+h), this is equivalent to (r=ij), i.e. (|ij|\le h). Thus the full agreement mask is the union of its two axis strips and four copies of the divisor Ferrers region under the hyperbola. Its size is
[
F(h)=1+4h+4\sum_{d=1}^h\lfloor h/d\rfloor ,
]
strictly increasing, even including (F(0)=1).

This condition holds for every actual edge and every direct seam between the two chart labels for a fixed n. On the 4n−1 chart the even-edge moduli obey (m=2M'+1), with (M') the successor label, so their gcd is 1. For odd steps the successor label is (3m+2+4\epsilon); hence the gcd is at most 3. The least common multiple is then at least the square of the smaller modulus divided by 3, whereas (h^2+h=(m_{\min}^2-1)/4). On the 4n+1 plus chart the corresponding gcd is 1 on both types of edge, and the two chart labels for a fixed n differ by 2 and are odd. These are exact named-cell identifications, not a common CRT quotient between the two table rings.

## Two-area inverse, including the cost of dropping the sign

Decode the areas of an edge and its successor to (u=\min(n,T_\epsilon(n))), (v=\min(T_\epsilon(n),T_\epsilon^2(n))) using the common 4n−1 chart and the strictly increasing function (F(2u-1)). Then:

- If u is even, (n=2u): an even source always descends, whereas an ascending source is odd.
- If u is odd and (v\ne u), (n=u). If (n=2u), the next edge ascends from u and repeats u.
- If u is odd and (v=u), (n=2u), except on the minus 1↔2 cycle. Indeed an odd ascending source u has even successor (3u+\epsilon), and (v=(3u+\epsilon)/2>u) unless (u=1,\epsilon=-1).

Thus the uncolored overlap movie recovers the source on each step, except a genuine two-phase ambiguity in the minus 1↔2 cycle, where every area is identical. One area cannot suffice: both odd u and 2u have the same first area. The variable chart labels are *not* needed to decode which sign is playing: at any odd ascent with (v>u), (2v-3u=\epsilon). If the sign is initially unknown, halve through the initial even run until seeing such an ascent, or encounter the repeated-area minus cycle. Consequently the two rail graphs, with the minus 1↔2 two-phase quotient only, are represented faithfully by their overlap movies.

## Consequence and exact limit for descent

A nonperiodic movie cannot keep visiting a bounded area: it would revisit one of finitely many states and therefore become periodic. Conversely a trajectory that evades the known plus cycle can be either an unrelated periodic movie or a movie whose overlap areas tend to infinity. The ordinary strong-induction descent target becomes: for each initial odd (n>1), some later overlap area falls strictly below (F(2n-1)). That is an exact reformulation, not a proof of the fall.

A finite patch of named cells alone does not enforce that inequality. With the odd step immediately followed by one halving, an all-odd prefix of length k exists exactly for (n\equiv-\epsilon\pmod {2^k}): add \(\epsilon\) and each step multiplies by 3/2. In particular the least positive start for such a plus prefix is (2^k-1); on the minus side, excluding the stationary shorthand start 1, it is (2^k+1). Arbitrarily large representatives keep every prescribed bounded patch in the common core through these growing prefixes. This distinguishes observing the entire expanding Ferrers boundary from checking a fixed shared patch. A uniformly shrinking bound would have to address mixed parity itineraries, not merely the overlap compatibility of finitely many cells.

```js
const T=(n,e)=>n%2?3*n+e:n/2;
function bal(a,m){const r=((a%m)+m)%m;return r>(m-1)/2?r-m:r;}
function F(h){let n=1+4*h;for(let x=1;x<=h;x++)n+=4*Math.floor(h/x);return n;}
for(const e of [-1,1])for(let n=1;n<=48;n++){
 const ns=[n,T(n,e),T(T(n,e),e)], m=ns.map(n=>4*n-1), h=(Math.min(m[0],m[1])-1)/2;
 let c=0;
 for(let x=-h;x<=h;x++)for(let y=-h;y<=h;y++){
   const ok=bal(x*y,m[0])===bal(x*y,m[1]);
   if(ok!==(Math.abs(x*y)<=h))throw Error("cell");
   c+=ok;
 }
 if(c!==F(h))throw Error("area");
 const [u,v]=[Math.min(ns[0],ns[1]),Math.min(ns[1],ns[2])];
 if(!(e<0&&u===1&&v===1)&&(u%2===0||u===v?2*u:u)!==n)throw Error("inverse");
}
for (const e of [-1,1]) for (let n=2;n<=20000;n++){
 if(e<0&&n===2)continue;
 let x=n,j=0;while(x%2===0){x/=2;j++;}
 const q=(n+e); if(e<0&&x===1) continue;
 let y=n,k=0; while(y%2===1&&k<30){y=(3*y+e)/2;k++;}
 let z=q,l=0;while(z%2===0){z/=2;l++;}
 if(k!==l)throw Error("odd prefix");
}
console.log("Exactly verified cells, areas, reconstruction, and odd prefixes.");
```

## The two residue charts have a divisor-shell seam

Let the *integer* core of modulus \(m\) consist of coordinates whose ordinary product already lies in its centered residue interval. The cores of \(4n-1\) and \(4n+1\) are nested. The latter adds four new axis cells plus the four signed copies of every positive factorization \(ij=2n\). Thus the exact shell length is
\[
F(2n)-F(2n-1)=4(1+\tau(2n)).
\]
The transposition of the positive factor pairs is free except at the square root. The shell length is consequently \(0\bmod 8\) exactly at \(n=2k^2\); otherwise it is \(4\bmod 8\). This connects the opposite-residue charts to the diagonal involution in the divisor Ferrers picture and supplies a square detector without preserving every cell. This square detector is not an orbit invariant or a descent statistic.
