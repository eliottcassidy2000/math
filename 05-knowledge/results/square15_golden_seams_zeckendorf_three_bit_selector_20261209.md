# Golden closures of the 8–9 square-sum path and a three-bit Ferrers selector

**PROVED:** two infinite asymmetric Fibonacci families of square-sum closures preserving all fourteen old edges at size 15; exact Zeckendorf outer-root stripes; a five-state three-bit mark that recovers both fresh labels' low bits; and a mark that actually controls an increasing number of requested suffix positions. Also a constructive family for other endpoint sums. **This is about prescribed sparse closures, not a new proof of general consecutive-prefix Hamiltonicity.**

**Inheritance / transfer.** Use the [eight-phase 8–9 path and symmetric Pell closures](square_sum_15_eight_phase_clock_and_two_pell_closures_20261209.md), the [8–9 / 343 split and square-shell rigidity](square15_endpoints_and_343_split_clock_20261209.md), the [odd-sheet cycle construction](square_sum_odd_sheet_seam_and_chanpak_cube_selector_20261209.md), [Ferrers low-end marking and phase](zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md), [ABC stripe words](ferrers_zeckendorf_stripe_lanes_20261203/README.md), the [five legal three-bit cells](tournament_cube_zeckendorf_ferrers_packing_20261209.md), and the [20/10 first-return schedule](aliquot_20_metagraph_10_radix9_64_first_return_20261209.md). The new tool is to change the *relative slope of the two outer square roots* so that the closure moves from \(\mathbf Q(\sqrt2)\) to \(\mathbf Q(\sqrt5)\), then use the contracting embedding to turn the integral closure into an exact low-end Ferrers controller. For ordinary unmarked square-sum existence see [Gerbicz's construction](https://mersenneforum.org/showthread.php?p=477787); the boundary request here is different.

## 1. Close the original path without touching its interior

The inherited unique size-15 path starts at 8 and ends at 9. To close it by two fresh vertices, use
\[
 8\ \xrightarrow{A^2}\ U=A^2-8
 \ \xrightarrow{C^2}\ V=B^2-9
 \ \xrightarrow{B^2}\ 9 .
\]
The condition is \(A^2+B^2-C^2=17\). The old equal-outer-root case gives the first sparse closure \(8,41,40,9\) and two norm-\(-17\) Pell rails over \(\sqrt2\). Instead impose \(B=2A+b\); completing the square gives
\[
           (5A+2b)^2-5C^2=85-b^2.
\]
Choose \(b=\pm9\). This gives norm **4** in the golden field. Write \(F_0=0,F_1=1\) and \(L_0=2,L_1=1\) for Fibonacci and Lucas numbers. The complete positive fresh families at these slopes are
\[
 A=\frac{L_n-2b}{5},\qquad B=\frac{2L_n+b}{5},\qquad C=F_n,
 \quad
 \begin{cases}
 b=-9,\ n=8+4j,\\
 b=+9,\ n=10+4j,
 \end{cases}\qquad j\ge0.
\]
To see completeness, \(X^2-5C^2=4\), \(X,C>0\), gives the positive norm-one unit \((X+C\sqrt5)/2\in\mathbb Z[\varphi]\). Such units are exactly positive powers of \(\varphi^2\): reduce into \([1,\varphi^2)\) by powers and use the integer trace, at least 2 and strictly less than 3 on that interval. Hence \(X=L_n,C=F_n\) with even \(n\). The Lucas recurrence gives \(L_n\equiv2,3\pmod5\) alternately over even indices, forcing respectively \(n\equiv0,2\bmod4\) for the two slopes. The smaller candidates fail freshness directly. At the stated starts \(B>A>0\), \(V>U>15\), and all grow. The first negative-offset result is \(8,161,280,9\) with roots \((13,21,17)\) in edge order. The first positive-offset result is \(8,433,2592,9\) with roots \((21,55,51)\).

The construction itself is not limited to this pair. For any distinct positive endpoint labels \(x,y\) with \(x+y=(b^2+4)/5\), \(b\equiv\pm1\bmod5\), the same unit formulas give infinitely many \(x,A^2-x,B^2-y,y\) three-edge bypasses, for the even index class with \(L_n\equiv2b\bmod5\). Pick the index sufficiently large to clear **any prescribed finite forbidden label set**. For odd \(b\) the endpoint sum is odd and includes the consecutive-port choice \(x=(D-1)/2,y=(D+1)/2\) when \(D=(b^2+4)/5>1\). Thus this operation preserves a marked path, rather than trying to reconstruct a path from the sum of its endpoints. In our case adjoining either bypass makes a physical 17-cycle. Feeding that cycle to the previously proved odd-sheet seam operation gives actual marked square-sum cycles of lengths \(17\cdot3^k\) on sparse sets, with the projection of the original 8–9 seam retained. No new numerical hypothesis is needed between these two steps.

## 2. Outer roots already form exact Ferrers stripes

Let \(Z(t)\) be the occupied indices of the canonical Zeckendorf representation, with first usable index 2. The difference \(L_{n+4}-L_n=5F_{n+2}\) gives \(A_{n+4}-A_n=F_{n+2}\). Thus for \(b=-9\) the support of \(A\) is \(\{7\}\cup\{10,14,\ldots,n-2\}\); for \(b=+9\) it is \(\{8\}\cup\{12,16,\ldots,n-2\}\), with empty progressions allowed. There are no adjacent indices to normalize. The support of \(B\) is
\[
 \{2,4,n-1\}\ \cup\
 \begin{cases}
 \{9,13,\ldots,n-3\},& b=-9,\\
 \{7,11,\ldots,n-3\},& b=+9 .
 \end{cases}
\]
The two initial values verify the starts. Advancing \(n\) by four replaces the top \(F_{n-1}\) by \(F_{n+3}+F_{n+1}\) and leaves the other summands untouched, since \(F_{n+3}+F_{n+1}-F_{n-1}=2F_{n+2}\). This remains a legal word. In particular the two outer roots always carry low words \(000,101\), while the original endpoints \(8=F_6\), \(9=F_6+F_2\) carry \(000,001\). Here all words are printed \(d_4d_3d_2\); the two marks describe different parts of the splice.

## 3. Read the two fresh labels with one three-bit mark

Set \(\alpha=1/\varphi\) and \(\tau(t)=\{\alpha(t+1)\}\). Write \(e(t)=\sum_{i\in Z(t)}(-1)^i\alpha^i\). Binet gives \(\tau(t)=\alpha-e(t)\): the finite legal sums satisfy \(-\alpha^2<e(t)<\alpha\). Fixing a low suffix restricts \(e\) to an interval obtained by bounding the remaining alternating tail. In detail, the allowable tail from an even index \(i\), with no preceding 1, has closure \([-\alpha^i,\alpha^{i-1}]\); the odd case is its negative. At each step the skip interval and the translated take interval (then skip the adjacent bit) partition the old interval at one shared endpoint, by \(\alpha+\alpha^2=1\). The extreme tails require infinitely many bits. Thus this is an exact decoder in the interior of every cylinder. For the first three slots the five increasing \(\tau\) intervals have masks \(5,1,4,0,2\), with cuts approximately \(0,.145898,.381966,.527864,.763932,1\); exactly these cuts are \(0,\alpha^4,\alpha^2,\alpha-\alpha^5,\alpha+\alpha^4,1\).

Squaring the roots does not require a quadratic carry replay. Since \(L_n^2=L_{2n}+2\) for even \(n\), the actual fresh labels satisfy
\[
 U=(L_{2n}-4bL_n+126)/25,\qquad
 V=(4L_{2n}+4bL_n-136)/25 .
\]
Use \(\alpha L_m=L_{m-1}+\sqrt5\,\alpha^m\) for even \(m\). The limiting phases of \(U,V\) along a fixed \(n\bmod20\) are
\[
 \big\{(r+151\alpha)/25\big\},\qquad \big\{(s-111\alpha)/25\big\},
\]
where \(r=L_{2n-1}-4bL_{n-1}\bmod25\) and \(s=4L_{2n-1}+4bL_{n-1}\bmod25\). The Lucas pair at indices 20,21 repeats the initial pair modulo 25. Along the negative-offset rail the five \((r,s)\) are \((8,12),(18,2),(3,17),(13,7),(23,22)\), in this order. The positive rail starts three places later in the same cycle. The perturbations from the limiting phases have absolute size at most \(4\alpha^n\) on the phase circle. For \(n\ge14\) this is less than .005, whereas every limiting phase is more than .008 from the three-slot cuts (the decimals can be bounded with \(.61803398<\alpha<.61803400\)). At \(n=8,10,12\) check the integer labels directly. This gives:

| phase | \(U\)'s three bits | \(V\)'s three bits |
|---:|:---:|:---:|
| 0 | 101 | 000 |
| 1 | 100 | 001 |
| 2 | 010 | 010 |
| 3 | 001 | 000 |
| 4 | 000 | 101 |

Thus only **one** three-bit mark is needed at the splice: retain \(U\)'s three bits and recover \(V\)'s when requested. It runs through every legal word exactly once, so its phase has exact period five and two bits cannot distinguish it. Mark 000 on the outer root is not the same observable as mark 000 on the fresh site. Similarly the three-slot local graph of allowed Zeckendorf edits is not being called a pentagonal cycle: the pentagonal phase rotation here comes from the Fibonacci **closure**, not an assertion of one-slot adjacency.

## 4. The same mark determines an *increasing* suffix, without storing the suffix

For a request for \(\ell\) low bits (indices \(2,\ldots,\ell+1\)), if \(n\ge\ell+26\), the three-bit phase mark of \(U\) determines **both** suffixes exactly, by decoding the two limiting phases at that resolution. This works even when \(\ell\) increases linearly with the index of the Lucas parameter. Keep the actual parameter only when an actual large label or a range check is requested.

Indeed each level-\(\ell\) cylinder boundary \(\xi\) belongs to \(\mathbb Z[\alpha]\). Under conjugation \(\alpha\mapsto-\varphi\), there is a bound \(|\xi'|\le3\varphi^{\ell+3}\) from the geometric series of the fixed low powers and the first tail power. The limiting phases have conjugates of absolute value below 15. Neither limiting phase equals a boundary, since its coefficient of \(\alpha\) in the basis \(1,\alpha\) is \(151/25\) or \(-111/25\), unaffected by taking fractional parts. For either limit \(\tau_*\), use the integer norm of \(25(\tau_*-\xi)\ne0\). Its conjugate is bounded by \(150\varphi^{\ell+3}\), giving
\[
          |\tau_*-\xi|\ \ge\ (3750\,\varphi^{\ell+3})^{-1}
                    \ >\ \alpha^\ell/20000.
\]
Include 0 and 1 among the boundaries. The true phase follows from the limit without crossing any cylinder boundary because \(4\alpha^n<\alpha^\ell/20000\) for \(n\ge\ell+26\). The short mark therefore selects two limiting addresses, and the exact lift pays only for requesting more resolution. It does not carry the full number: the high digits still depend on the chosen return index.

**Cross-scale transfer.** The phase increment \(n\mapsto n+4\) adds one modulo five. With a marked origin, the previous 20-phase order-41 rail projects by \(2^j\mapsto2^{4j}\) to the same five-step phase clock. Along the previously selected radix-nine first-return rail one can attach exactly this three-bit suffix selector, and retain the index separately for a literal splice. The quotient synchronizes the requested low data; it does not prescribe the large root, and no new modulus compatibility is being assumed. The underlying mechanism is: a congruence encodes the phase, a contracting conjugate certifies which readout applies, and the two are composed before forgetting the large number.

## Replay

~~~js
const assert=(b,m)=>{if(!b)throw Error(m)};
const F=[0n,1n], L=[2n,1n];
for(let i=2;i<=840;i++){F[i]=F[i-1]+F[i-2];L[i]=L[i-1]+L[i-2];}
const Z=x=>{const a=[];for(let i=F.length-1;i>=2;i--)if(F[i]<=x){a.push(i);x-=F[i];}if(x)throw Error("greedy");return a;};
const bit=x=>Z(x).filter(i=>i<=4).reduce((s,i)=>s+(1<<(i-2)),0);
assert(L[20]%25n===2n&&L[21]%25n===1n,"Lucas modulo 25");
const S=[8,1,15,10,6,3,13,12,4,5,11,14,2,7,9];
assert(new Set(S).size===15&&S.slice(1).every((v,j)=>[9,16,25].includes(v+S[j])),"old path");
const M=[[5,0],[4,1],[2,2],[1,0],[0,5]];
function row(n,b){
 const A=(L[n]-2n*b)/5n,B=2n*A+b,U=A*A-8n,V=B*B-9n;
 assert(5n*A===L[n]-2n*b&&5n*B===2n*L[n]+b,"integrality");
 assert(A*A+B*B-F[n]*F[n]===17n&&U>15n&&V>U,"three-edge closure");
 assert(bit(A)===0&&bit(B)===5,"outer Fibonacci suffix");
 return [U,V];
}
for(const [b,start,jump] of [[-9n,8,0],[9n,10,3]])for(let n=start;n<=380;n+=4){
 const U=row(n,b),V=row(n+20,b);
 assert(U.map(bit).join()===M[((n-start)/4+jump)%5].join(),"short selector");
 for(let k=0;k<2;k++){
  const tail=a=>Z(a).filter(j=>j<=n-25).join();
  assert(tail(U[k])===tail(V[k]),"growing suffix under phase return");
 }
}
console.log("Golden closures, period-five mark, and longer suffix agreement checked");
~~~
