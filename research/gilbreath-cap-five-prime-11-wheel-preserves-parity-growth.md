# The prime-11 wheel leaves both cap-five parity growth rates unchanged

The [joint 3·5·7 wheel](https://github.com/eliottcassidy2000/math/blob/2174c77f1306eed3ff698583315cf2c78729cac1/research/gilbreath-cap-five-joint-357-wheel-parity-growth-split.md) has exact growth bases √3 at odd widths and √(2+√2) at even widths. Adding 11 to the same translated half-gap wheel gives exactly the same two bases. The lower bounds use the old boundary words but lift their residue centers jointly; no change to the comparison signs is needed.

Use scaled prime residues (divide by 2 modulo 1155) and write c for the common translation of raw half-gaps. All residues visited must be units.

* Odd: use c=574, initial residue 463, and prefix (2,0,1,2,5,0) to reach 452. Make j odd-even pairs from the state set (452,454), returning to 452. Append (1,0,1,2,5,2,3,4,2) to end at 1018. The matrix on the two states is ((1,1),(2,2)), with Perron eigenvalue 3. Width is 15+2j.
* Even: use c=575, initial residue 29, and prefix (3,5,4,1,0) to reach 607. Make j pairs from (607,611,613,617), returning to 607. Append (5,4,1,0,2) to end at 29. The four-state matrix is the same one with Perron eigenvalue 2+√2 as in the base proof. Width is 10+2j.

These are primitive blocks, so every sufficiently large width of the appropriate parity realizes the base. The upper bounds follow by forgetting the 11 restriction. In both constructions the prefixes and suffixes are literal raw tape words from the previous wheel proof, so restoring the residue charts does not affect the boundary condition. Each paired transition passes an odd height (1,3,5) followed by an even height (0,2,4). The common shift is positive, so even a raw zero yields a positive half-gap.

## Why 11 is spare in these packets

A lift with no entropy loss can be checked without constructing the 1155-state observer. For a fixed shift c, place each old recurrent residue, and each intermediate residue used by an internal edge, on the same local chart mod 11. If those chart values together avoid one translate of zero, take that translate as the new starting residue. The exact check below includes the endpoints; it prevents the inaccessible-maximizer problem from resurfacing in the lifted component.

```js
const P=1155, g=(a,b)=>b?g(b,a%b):a;
function walk(c,s,T){
 for(const t of T){
  s=(s+c+t)%P;
  if(g(s,P)!==1)return -1;
 }
 return s;
}
for(const [c,s,L,B,R,end,expected] of [
 [574,463,[2,0,1,2,5,0],[452,454],[1,0,1,2,5,2,3,4,2],1018,"1,1,2,2"],
 [575,29,[3,5,4,1,0],[607,611,613,617],[5,4,1,0,2],29,"1,1,0,0,1,2,1,0,0,1,2,1,0,0,1,1"]
]){
 if(g(s,P)!==1||walk(c,s,L)!==B[0]||walk(c,B[0],R)!==end)throw Error("seam");
 const M=B.map(a=>B.map(b=>[1,3,5].flatMap(x=>[0,2,4].map(y=>walk(c,a,[x,y]))).filter(t=>t===b).length));
 if(String(M)!==expected)throw Error(M);
}
```

The exact transfer states are an example of separating a return profile from the choice of compatible seam, as in the [Frobenius clock](https://github.com/eliottcassidy2000/math/blob/0281ab6cffd0e5c451c53aa2e4b29258b819d91b/research/witt-quinary-graded-corner-base-change-spectrum.md). This counts admissible tapes under finite wheels, not consecutive-prime blocks.

## Uniform extension to every prime above 7

For the odd construction, 2c≡−7 mod 1155; for the even construction, 2c≡−5. Preserve 2c≡−σ at each added prime (σ=7 or 5). In doubled residue coordinates each individual step is then exactly 2t−σ. On every allowed return pair the sum is twice the change in the named block coordinate. Thus actual cumulative offsets in these coordinates, measured from the beginning of the tape, are confined modulo every tested prime to the same **finite** integer list, independent of j:

    odd:  -45,-43,-42,-39,-34,-27,-23,-22,-19,-18,-15,-10,-3,0
    even:  -2,0,1,2,6,9,10,13,14,18,21,22,26

To reproduce each list: start at zero and accumulate 2t−σ along the prefix to reach a value b. For each block coordinate v relative to the first state (odd: 0,2; even: 0,4,6,10), include b+2v. For every retained pair (a,d) at v include the intermediate b+2v+2a−σ, where the pair is retained iff v+a+d−σ is another block coordinate. Include the tail offsets obtained by walking from b. This gives the lists by integer arithmetic. The odd list occupies ten residue classes mod 13 and the even list occupies nine, so both permit a starting translate there. At all primes ≥17 both lists are shorter than the prime and therefore admit a translate. At 11 and below use the explicit chart above, separate from any formal negative shift. For any **finite** set of new odd primes, CRT combines all these choices, and one may take the resulting c positive.

Consequently the exponential bases are unchanged for **every finite prime wheel containing 3,5,7**, however far the prime cutoff. This is also a warning about interchanging quantifiers: each finite wheel gets a possibly different c. Fixing a positive *integer* c makes every nonempty returning pair loop advance by a nonzero integer multiple of 2c+σ in these adjusted coordinates. In particular, for a loop repeating the same pair, its cumulative positions hit all classes at any prime not dividing its loop advance once the repeat count is sufficiently long. The theorem does not provide one positive translation that survives all prime wheels at all lengths.

### All-prime admissibility at each width, with one shift for the entire subfamily

At width k there are k+1 cumulative prime sites. A prime p>k+1 cannot be exhausted by k+1 sites, no matter which common shift is used. For p=2 use even actual gaps, so the sites are all one residue. Therefore choose the CRT shift only through p≤k+1 (including 3,5,7 and 11 anyway). This single positive shift works for **all prime wheels simultaneously for every tape in the exhibited width-k subfamily**, with the starting residue allowed to vary by prime, as in the usual definition of admissibility. Thus the odd/even bands have their same **exact all-prime-admissible exponential bases** √3 and √(2+√2). This still does not imply prime realization, let alone consecutive primes unconditionally.

One can also bound the needed shift without using estimates for prime density. For an added prime p>14, choose a nonzero safe starting residue using the finite offset list; the shift is independent of which starting residue is chosen. Taking the least positive CRT representative gives c no bigger than the product of the odd primes through max(k+1,11), which is at most max(k+1,11) factorial. No fixed positive shift for all lengths is needed for the all-prime-admissibility assertion.
