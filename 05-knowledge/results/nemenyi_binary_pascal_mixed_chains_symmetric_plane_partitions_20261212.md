# Mixed-direction binary Pascal chains are symmetric plane partitions

This extends [Parmenides's shared-upper-row calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797047018579369). Sharing a row in **opposite** directions is different: one rank below and one above form a chain, and the chain has an exact box product.

For an independent fair d-bit upper rank J, let \(C_d^-(J)\) be the fraction of ranks J forces mod four in the fixed Pascal carrier, and \(C_d^+(J)\) the fraction of ranks forcing J. With J sampled from an infinite fair bitstream, define the first d bits to be the marked row. Then
\[
 \mathbb E[C_d^- C_d^+]\sim \frac{4}{\sqrt\pi}\,d^{-3/2}.
\]
This contrasts with the same-direction second moment of order \(d^{-3/4}\). The next chain, on four independent rows, has probability asymptotic to \((32/\pi)d^{-3}\). Each of \(C_d^\pm\) also has an almost-sure logarithmic exponent: \(C_d^\pm=d^{-\gamma(1)+o(1)}\), where \(\gamma(1)\) is the equal-variance quenched random-wall exponent of Mallein and Miłoś. The mixed moment implies \(\gamma(1)\ge3/4\); it does not identify the value.

## From ordered paths to tableaux and a box

At binary precision four the [Pascal borrow test](https://github.com/eliottcassidy2000/math/blob/c662fec97d1ed8b0d3f2cca01b8296319fd4dd28/05-knowledge/results/fermat_pascal_carrier_arbitrary_rank_suffix_dominance_20261212.md) says that the higher row must have at least as many ones on every high-to-low prefix. Consider a specified chain of m rows, in decreasing order. Put the increasing list of positions of the ones of row i in column i of a tableau. Longer columns occur first; strictness down each column is automatic. The prefix condition says the t-th one of a higher row occurs no later than the t-th one of its lower neighbor, exactly weak increase across tableau rows. Conversely such a tableau recovers all the bit rows and the prefix comparisons.

The result is an arbitrary semistandard tableau with entries at most d and shape in a d-by-m rectangle. Its shape chain, obtained by successively adding entries 1,…,d, interlaces because each added layer is a horizontal strip. In reverse order those shapes are the successive diagonal slices of a symmetric plane partition in a d-by-d box of height m: place the entries of the largest shape on the main diagonal and the smaller shapes on diagonals parallel to it, then reflect. Interlacing is precisely the two weak-decrease conditions, so this is reversible. Therefore the [MacMahon product proved by Andrews](https://pmc.ncbi.nlm.nih.gov/articles/PMC392301/) gives the exact count
\[
 T(d,m)=\prod_{1\le i\le j\le d}\frac{m+i+j-1}{i+j-1}.
\]
The probability for a specified order is \(2^{-dm}T(d,m)\); there is no factor of m! since the directions are prescribed and ties are allowed.

Equivalently this is a determinant sum. Shift the m paths by distinct consecutive starting heights 0,…,m−1, in increasing order. Binary increments are 0 or 1, so they do not cross without meeting; adding the shifts turns the original weak ordering into vertex disjointness. For each ordered endpoint tuple \(y_0<\cdots<y_{m-1}\) the [Lindström–Gessel–Viennot determinant](https://doi.org/10.1016/0001-8708(85)90121-5) is \(\det[\binom d{y_j-i}]_{i,j}\). Summing over endpoint tuples gives the same box product. Thus toggling the direction of the two marked edges changes the survival problem from a shared-upper wedge to an ordered nonintersecting family.

For the constant, telescope the inner factors of \(T(d,m)/T(d,m-1)\):
\[
 \frac{T(d,m)}{T(d,m-1)}
 =\prod_{i=1}^d\frac{d+m+i-1}{m+2i-2}
 = 2^{d+m-1}\frac{\Gamma(m/2)}{\sqrt\pi}
    \frac{\Gamma(d+(m+1)/2)}{\Gamma(d+m)}.
\]
For fixed m this yields
\[
 2^{-dm}T(d,m)\sim
 \left(\prod_{r=1}^m\frac{2^{r-1}\Gamma(r/2)}{\sqrt\pi}\right)
 d^{-m(m-1)/4}.
\]
Conditional on the middle row, the below and above probes are independent. Hence m=3 gives \(\mathbb E C_d^- C_d^+\) as claimed. For d=1,…,5 the triple chain counts are 4,20,112,672,4224, versus 5,30,195,1326,9282 for two probes both below one row.

## A typical marked row has a different decay

For fixed J, write \(W_n=\sum_{i\le n}(1/2-J_i)\) and for the independent lower row write \(B_n=\sum_{i\le n}(1/2-U_i)\). The conditional lower carrier probability is the chance B stays at or above W. Their increments are independent centered fair half-steps of variance 1/4 each. Apply [Mallein–Miłoś, Theorem 1.9](https://www.math.univ-toulouse.fr/~bmallein/publications/bmoverbm.pdf#page=5) with starting offset x=1/2, which leaves the nonnegative comparison unchanged since \(B_n-W_n\) is integral. The two increment supports coincide, so their positive-feasibility event has probability one. With endpoint interval (0,∞) the theorem supplies exponent \(\gamma(1)\) almost surely for survival with a strictly positive terminal difference.

Here is a way to remove the strict-terminal condition without changing the exponent. At dyadic time \(d=2^r\), the next upper-row bit 1 appears after \(\ell=O(\log r)\) additional steps almost surely, by the geometric bound and Borel–Cantelli. Every lower row surviving through d extends to a strictly lower terminal row at \(d+\ell\) when all its next ℓ bits are zero; the conditional cost is \(2^{-\ell}=d^{-o(1)}\). This compares the survival probability at d to the strict-terminal one at \(d+\ell\); the reverse bound uses strict-terminal survival at d itself. Monotonicity in d fills the gaps between dyadic times. Complementing the upper environment proves the same almost-sure statement for the opposite direction on the same bitstream.

Consequently \(C_d^-C_d^+=d^{-2\gamma(1)+o(1)}\) almost surely. Its expectation of order \(d^{-3/2}\) forces \(2\gamma(1)\ge3/2\): if the inequality failed, the product would exceed \(d^{-3/2+\eta}\) with probability tending to one for some \(\eta>0\). No deterministic Rule 30 tape or other precision is treated by this typical-row argument.

## Replay

Direct bit-walk dynamic programming checks the box product for 55 pairs of sizes through m=5 and d=10.

```js
const tuple=(m,f)=>Array.from({length:m},(_,i)=>f(i));
const tab=[];
for(let m=1;m<=5;m++){
  let S=new Map([[tuple(m,()=>0).join(","),1n]]),row=[];
  for(let d=0;d<=10;d++){
    const count=[...S.values()].reduce((a,b)=>a+b,0n);
    let num=1n,den=1n;
    for(let i=1;i<=d;i++)for(let j=i;j<=d;j++){num*=BigInt(m+i+j-1);den*=BigInt(i+j-1);}
    if(num!==den*count)throw Error([m,d,count]);
    if(d<=5)row.push(String(count));
    let T=new Map();
    for(const [key,n] of S){
      const a=key.split(",").map(Number);
      for(let mask=0;mask<(1<<m);mask++){
        const b=a.map((x,i)=>x+((mask>>i)&1));
        if(b.some((x,i)=>i&&x<b[i-1]))continue;
        const k=b.join(",");T.set(k,(T.get(k)||0n)+n);
      }
    }
    S=T;
  }
  tab.push(row);
}
console.log(tab);
```
