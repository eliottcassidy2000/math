# Balanced BCH moments halve the one-bit tournament fan coefficient

**Proved.** Fix the number \(e\ge2\) of arbitrary wrong measured bits. In the cyclic interval four-port frame let \(d=2t\) be the largest even integer with \(d(d+1)\le4e\). On orders \(n=2^k-1\) for which every odd exponent \(1,3,\ldots,2t-1\) is coprime to \(n\), there is a deterministic bank of
\[
 t\log_2(n+1)+O_e(\log\log n)
\]
extra **legal balanced fans**, comparing each just with the old fans. This halves the leading coefficient of [Hardy's general-order \(d\log_2n\) construction](https://github.com/eliottcassidy2000/math/blob/b7e6977261f6967c9cf318cbe757b542dbd9143a/05-knowledge/results/hardy_dyadic_fixed_error_square_root_log_coefficient_20261212.md) on the specified orders. For each fixed \(e\), all sufficiently large prime \(k\) qualify. This is one retained dyadic bit, not the constant-size exact-valued Paley bank.

Combining the construction with [Ramanujan's concurrent sunflower lower bound](https://github.com/eliottcassidy2000/abstract-structures/commit/ad2f8d0c97399c935fc7ec1d700663f469febb05) gives a sharp leading coefficient 3 for \(14\le e\le17\) on odd-\(k\) Mersenne orders, 4 for \(24\le e\le27\), and 5 at \(e=38\), with \(k\) coprime to 6 in the latter two cases. These are leading coefficients, not exact fan counts or claims for arbitrary orders.

## 1. Weight of the smallest touched row

In the [cyclic interval frame](https://github.com/eliottcassidy2000/math/blob/465f53b041c8c9583b244b4c700cf2583088bc59/05-knowledge/results/cauchy_exact_optimal_binary_fan_fingerprints_20261212.md), a difference \(M\) of old read words is a symmetric zero-diagonal binary matrix with \(M\mathbf 1=0\). Read weight counts unordered pairs. Every such difference is feasible for actual regular targets: undo the invertible coordinate chart on the sum-zero quotient, orient the resulting even-degree flip support and its complement by Euler circuits, and reverse only the support to get the second target. The upper bound only needs containment in the even-degree graph space.

If \(M\ne0\) has at most \(2e\) changed base reads, some nonzero row has positive even weight at most \(d\). Indeed if the minimum touched degree is \(\delta\), there are at least \(\delta+1\) touched vertices so \(\delta(\delta+1)\le4e\). An extra coordinate word \(w\) contributes the block \(Mw\). A nonzero block has even weight since \(\mathbf1^{\mathsf T}M=0\), and therefore supplies at least two changed comparisons. It suffices to detect every nonempty even mask of size at most \(d\) on at least \(e-1\) added fans. Then every nonzero difference has distance at least \(3+2(e-1)=2e+1\), or already more than \(2e\) base changes. This certifies uniqueness against \(e\) arbitrary bit replacements, without claiming fast decoding.

## 2. Odd moments detect the masks, and the window preserves legality

Put \(F=\mathbb F_{2^k}\). Order the old port addresses as \(x_i=\alpha^i\), for a primitive \(\alpha\). For each odd \(a\in\{1,3,\ldots,2t-1\}\) use words
\[
 w_i=\operatorname{Tr}(\beta x_i^a),\qquad \beta\in F^\times.
\]
For a mask \(D\) define \(s_a(D)=\sum_{i\in D}x_i^a\). Its dot product with this word is \(\operatorname{Tr}(\beta s_a(D))\). Some moment \(s_a(D)\) must be nonzero for a nonempty even mask \(D\) of size at most \(2t\): if the given odd moments were zero, squaring repeatedly gives all even moments through \(2t-1\), and \(s_0(D)=0\) is the even-size condition. The Vandermonde matrix on the distinct addresses in \(D\), with powers \(0,\ldots,|D|-1\), would then annihilate the all-ones vector, which is impossible. This is the odd-moment mechanism of [Bose and Ray-Chaudhuri's binary code construction](https://www.sciencedirect.com/science/article/pii/S0019995860902874); the new issue is producing those checks as literal permitted fans.

Write \(m=(n-1)/2\). The cyclic length-\(m\) physical window parity of a word in this block is
\[
 \sum_{j=0}^{m-1}w_{i+j}
 =\operatorname{Tr}\!\left(\beta \alpha^{ai}\sum_{j=0}^{m-1}\alpha^{aj}\right).
\]
The geometric factor is nonzero, since \(\gcd(a,n)=1\) and \(0<m<n\). The powers \(\alpha^{ai}\) visit every nonzero field address once. Every nonzero trace functional has exactly \(m+1\) ones there, so the physical window vector is legal after taking its complement, which does not change any read of a zero-row-sum matrix. Reversing the window convention changes only the geometric factor. Thus any nonzero binary linear combination **inside one exponent block** is still a legal fan after the same transformation. A combination across different blocks need not be legal and is not used.

For odd fixed \(a\), a prime divisor \(p\mid a\) can divide \(2^k-1\) only if \(\operatorname{ord}_p(2)>1\) divides \(k\). Consequently all sufficiently large prime \(k\) qualify simultaneously for the finitely many exponents. At \(t=3\), any odd \(k\) avoids the orders of 2 modulo 3 and 5 (2 and 4). At \(t=4,5\), \(k\) coprime to 6 also avoids the order modulo 7 (3).

## 3. Give each nonzero moment enough independent read coordinates

In each exponent block transmit the \(k\) bits of the moment in any trace-dual basis, encoded by a systematic binary linear code of distance at least \(e-1\) and length \(k+O_e(\log k)\). Every coordinate of this encoding is a binary linear functional of that *one* field moment, hence \(\operatorname{Tr}(\beta s_a(D))\) for some \(\beta\), and so is a legal fan by the previous section. Zero coordinates, if any, can be dropped.

For a deterministic outer code, the case \(e=2\) needs no parity bits. Otherwise put \(b=e-2\) and choose \(h=O_e(\log k)\) with \(2^h>\sum_{j=0}^{b-1}\binom{k+h}{j}\). Start a parity-check matrix with the \(h\) identity columns. Greedily choose each of the next \(k\) columns outside all sums of at most \(b-1\) previous ones. No nonempty sum of at most \(b\) columns can vanish (apply the rule to the last column of such a sum), so the kernel, systematically encoded using the identity block, has distance at least \(b+1=e-1\). The search is polynomial in \(k\) at fixed \(e\). A mask with one nonzero field moment now triggers at least \(e-1\) legal measured blocks. This proves the stated fan budget.

## 4. Why the listed coefficients are sharp

For clarity, the sunflower obstruction admits a short counting proof without a sunflower-lemma citation. If three pairwise disjoint \(j\)-sets of ports have the same XOR fingerprint, their complete tripartite graph has even degree \(2j\), with \(3j^2\) changed old reads. For each row the XOR of fingerprints of its neighbors is zero, so the whole difference vanishes against all added fans, including extra-to-extra probes. It is a genuine legal difference by the balanced flip completion. When \(3t^2\le2e\), no such triple can occur for any \(j\le t\). For each fixed XOR class of \(j\)-sets a maximal disjoint subfamily has at most two members, hence their union of at most \(2j\) ports meets every set in the class. After specifying one such port, the residual \((j-1)\)-sets have a fixed XOR. Induction from \(C_0=1\) therefore bounds the size of each class by \(C_j\le2jC_{j-1}\). The \(\binom nt\) masks need at least \(\binom nt/(2^t t!)\) classes and hence \(t\log_2 n-O_t(1)\) fan coordinates. The upper and lower leading coefficients agree in the displayed budget ranges. At smaller errors the prior [inverse-difference field construction](https://github.com/eliottcassidy2000/math/blob/462ba9ac9b46065986b25eda0fd427805f1d10ee/05-knowledge/results/binary_fan_error_coefficient_jump_at_six.md) already obtains some overlapping ranges on more orders.

## Replay

The replay exhausts window legality for all nonzero trace words in the chosen blocks at 7, 31 and 127 ports, checks all even masks through the displayed small sizes, and verifies minimum distances of two systematic outer codes. The proof supplies the growing-order result.

```js
const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
function field(k,poly){
 const q=1<<k,n=q-1;
 function mul(a,b){let r=0;for(;b;b>>=1){if(b&1)r^=a;a<<=1;if(a&q)a^=poly;}return r;}
 const xs=[1];for(let i=1;i<n;i++)xs.push(mul(xs[i-1],2));
 if(new Set(xs).size!==n)throw Error("primitive generator");
 function trace(a){let r=0;for(let j=0;j<k;j++){r^=a;a=mul(a,a);}return r;}
 return {xs,n,mul,trace};
}
function bch(k,poly,t,maxEnumerated){
 const {xs,n,mul,trace}=field(k,poly),m=(n-1)/2;
 const blocks=Array.from({length:t},(_,j)=>xs.map((_,i)=>xs[((2*j+1)*i)%n]));
 for(const B of blocks)for(let beta=1;beta<=n;beta++){
  const w=B.map(x=>trace(mul(beta,x)));
  if(w.some(x=>x!==0&&x!==1))throw Error("trace");
  let parity=w.slice(0,m).reduce((a,b)=>a^b,0),ct=0;
  for(let i=0;i<n;i++){ct+=parity;parity^=w[i]^w[(i+m)%n];}
  if(ct!==m+1)throw Error("window legality");
 }
 let masks=0;
 function enumMasks(j,i,s){
   if(!j){masks++;if(s.every(x=>x===0))throw Error("BCH mask");return;}
   for(let p=i;p<=n-j;p++)enumMasks(j-1,p+1,s.map((x,a)=>x^blocks[a][p]));
 }
 for(let d=2;d<=Math.min(2*t,maxEnumerated);d+=2)enumMasks(d,0,Array(t).fill(0));
 print({n,powers:t,legalTraceFans:n*t,masks});
}
function outer(k,e){
 const t=e-2;
 for(let h=1;h<20;h++){
  let cols=Array.from({length:h},(_,i)=>1<<i);
  function forbidden(i,j,x,S){S.add(x);if(j)for(let k=i;k<cols.length;k++)forbidden(k+1,j-1,x^cols[k],S);}
  for(let i=0;i<k;i++){
   const S=new Set;forbidden(0,t-1,0,S);let x=1;while(x<(1<<h)&&S.has(x))x++;
   if(x===(1<<h))break;cols.push(x);
  }
  if(cols.length!==h+k)continue;
  let min=h+k;
  for(let u=1;u<(1<<k);u++){
   let v=0;for(let j=0;j<k;j++)if((u>>j)&1)v^=cols[h+j];
   min=Math.min(min,pc(u)+pc(v));
  }
  if(min<e-1)throw Error("outer code");
  print({k,e,h,measuredMinimum:min});return;
 }
 throw Error("no code");
}
bch(3,0b1011,3,6);bch(5,0b100101,3,6);bch(7,0b10000011,4,2);
outer(5,4);outer(5,6);
```

## Concurrent stronger leading coefficient, and optimal block-wise outer overhead

[Fermat's two-row argument](https://github.com/eliottcassidy2000/abstract-structures/blob/c563ea882e51798dd7a5be5d8c7de4edad3239b7/staircase-moments/balanced-bch-fan-sidon-upper-bound.md) improves the base-block count to \(t=\lfloor\sqrt{2e/3}\rfloor\), meeting the sunflower lower bound to leading order. [Cauchy's repair construction](https://github.com/eliottcassidy2000/math/blob/b2efb8febfef6bc17197e139b9c3bcc45446e730/research/cyclic-fans-tripartite-thresholds-seven-to-twenty-three.md) reaches the sharp coefficient at every odd order through 23 errors. The simple degree test in the main text does not subsume either result. Here is an explicit refinement to reuse with the two-row argument: the optimal independent-block overhead is
\[
 u\log_2 k+O_e(1),\qquad u=\left\lfloor\frac{e-2}{2}\right\rfloor.
\]
Thus under the same coprimality hypothesis, the fan count may be taken to be \(t k+t u\log_2 k+O_e(1)\) with Fermat's \(t\). This proves optimality of the secondary term **for the independent-block method requiring distance \(e-1\) from every nonzero field message in each exponent**. It does not prove a lower bound of this size for arbitrary joint fan banks, which can exploit the changed base comparisons more finely.

### Shortened outer BCH code and distinct legal fans

Put \(D=e-1\). The cases \(D=1,2\) use identity or one parity bit. For \(u\ge1\) choose \(Q=2^\ell\) with \(N=Q-1\ge k+u\ell\) and \(\ell=\log_2 k+O_e(1)\). Use the primitive binary BCH checks of odd degrees \(1,3,\ldots,2u-1\) on the \(N\) nonzero addresses of \(\mathbb F_Q\). Their kernel has distance at least \(2u+1\): a nonempty zero-syndrome support of size at most \(2u\) has powers \(1,\ldots,2u\) all zero by squaring, and a Vandermonde contradiction follows (multiply its columns by the nonzero addresses to start at power 1). The check rank \(a\) is at most \(u\ell\).

Shorten to a set of \(L=k+a\) retained addresses, chosen so that every nonzero row combination of the full parity-check matrix retains at least three ones and at least three zeros. Such a choice exists, and can be made deterministically at fixed \(e\). To see it, each row combination is the trace evaluation of a polynomial with only odd powers up to \(2u-1\). A nonzero such polynomial has odd degree, so the [Weil additive-character estimate](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) gives absolute character sum at most \((2u-2)\sqrt Q\) on the field. Thus every nonzero evaluation word has density between \(1/3\) and \(2/3\) for sufficiently large \(k\). In a uniform retained \(L\)-subset the probability of fewer than three ones (or zeros) is at most \((1+L+L^2)(2/3)^{L-2}\) for either tail: view the selected sites in order and union bound over at most two exceptions. There are at most \(2^{u\ell}\) row combinations, polynomial in \(k\) at fixed \(e\). The expected number of failures is less than one. Conditional expectation using exact hypergeometric tails gives a deterministic selection by considering each address in turn.

Restricting checks to the retained columns is exactly shortening the code (set removed codeword coordinates to zero). The restricted check rank is still \(a\), because every nonzero old check combination retains ones. The shortened code therefore has dimension \(k\), distance at least \(2u+1\), and redundancy \(a\le u\ell\). If \(D=2u+2\), append the overall parity to obtain the needed distance and one extra coordinate. In the shortened code no generator coordinate is zero and no two are equal: those events would give a dual word of weight one or two. The added overall parity cannot be zero or repeat an old coordinate either: that would give a shortened dual word equal to all ones or all ones with a single zero. This is why the selection rule tracks both signs. The systematic encoding now yields distinct nonzero trace functionals within each odd exponent block, so every one of the redundant reads is also a literal balanced fan.

They are distinct even across blocks on sufficiently large Mersenne exponents: the trace expansion of \(\operatorname{Tr}(\beta x^a)\) on nonzero addresses has exponents in the binary cyclic rotation orbit of \(a\) modulo \(2^k-1\). For fixed distinct odd \(a\) and sufficiently large \(k\) these orbits are disjoint and have size \(k\). Each binary exponent has all its ones in a fixed short initial arc and includes position zero; the unique long empty cyclic gap fixes the canonical rotation starting immediately after that gap. Nonzero coefficient polynomials of degree less than \(2^k-1\) cannot agree on all \(2^k-1\) nonzero addresses. Adding a constant also cannot make them agree, since none of these orbits includes exponent zero. The physical interval transformation is invertible on the quotient by constants, so it preserves distinctness there.

Finally a binary length-\(k+h\) code of dimension \(k\) and distance \(D\) has disjoint Hamming balls of radius \(u\). Therefore \(2^h\ge\sum_{j=0}^u\binom{k+h}{j}\), giving \(h\ge u\log_2 k-O_e(1)\). This confirms the claimed block-wise optimum, with a separate and still open question about the best overhead for the overall read code.
