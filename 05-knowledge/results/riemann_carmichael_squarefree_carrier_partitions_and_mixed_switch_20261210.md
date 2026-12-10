# Squarefree odd totient parts factor into carrier partitions: the first mixed cost-two switch

Let the odd part \(D\) of a totient be squarefree, with prime set \(R\). Its odd preimages have an exact partition expansion by which input prime power supplies each prime of \(D\). On a two-row rail \(D=pq\), \(3<p<q\), suppose the two rows have separate cost-one carriers and their joint support is the **unique** minimum of cost two. Allow the free addition of 3 but ignore it when comparing carriers, since it supplies no odd factor. The smallest \(D\) where a genuine grade-one carrier change is possible but **neither one-row carrier can change at grade one** is
\[
D=29\cdot233=6757,\qquad 59\cdot467\ \longrightarrow\ 233^2.
\]
The change involves both rows: the squared carrier supplies 233 by its power and 29 by its predecessor. This is not an insertion-isolated minimum (3 remains a free insertion), nor a Carmichael counterexample.

## Partition formula for all squarefree odd parts

Each contributing odd prime power in an input has exponent one or two. A nonempty block \(B\subseteq R\) of odd factors can be supplied in exactly two ways:

* a prime \(\ell\) to exponent one with \(\operatorname{oddpart}(\ell-1)=\prod_{q\in B}q\);
* a square \(\ell^2\) with \(\ell\in B\) and \(\operatorname{oddpart}(\ell-1)=\prod_{q\in B\setminus\{\ell\}}q\).

In all cases the cost is \(w_\ell=v_2(\ell-1)\). A prime cannot be used by two disjoint nonempty blocks: if it was used twice to exponent one their predecessor products would coincide; if one occurrence were squared, its block would contain the entire predecessor block of the exponent-one occurrence. Two squares of the same prime would both use its row. Thus combinations of disjoint nonempty blocks introduce no support-conflict condition.

The primes contributing no odd factor are precisely Fermat primes used to exponent one. Let \(F(z)=\prod_{\ell\text{ odd Fermat prime}}(1+z^{w_\ell})\), interpreted coefficientwise. For a block \(B\), sum \(z^{w_\ell}\) over both types of carrier above, **except** for the square of a Fermat prime: use \(z^{w_\ell}/(1+z^{w_\ell})\) for that carrier to remove the incompatible free occurrence. Write this block series as \(C_B(z)\). The coefficient of \(z^s\) in
\[
F(z)\sum_{\pi\text{ a set partition of }R}\prod_{B\in\pi}C_B(z)
\]
is exactly the number of odd preimages of 2-adic cost \(s\) on the whole \(D\)-rail. In the empty case use the empty partition. Every selected nonfree prime power uniquely assigns its own block by the prime-power totient formula, proving the reverse count as well. The denominators in the refinement are just exact cancellation of incompatible free factors, not negative-weight arithmetic carriers. At target \(2^sD\) double the coefficient at \(s\) and add the coefficients below \(s\), as in the [odd-support formula](https://github.com/eliottcassidy2000/math/commit/699ca3a8290d557ce206e140993010703a7eee3a). Alternatively, one may compute the partition series on subsets by always placing the least remaining row in a block and recursing on its complement, in \(O(3^{|R|})\) block combinations after the block table is known.

## A parity filter finds the smallest cost-two example

With \(p,q>3\), a single-row cost-one carrier must be the mirror prime \(2p+1\) or \(2q+1\), since no Fermat square on either row has cost one. Primality forces \(p,q\equiv-1\bmod3\). Hence the cost-two mirrors \(4p+1,4q+1\) are composite. A Fermat square of cost two would require row 5; it is a genuine competing one-row carrier and must be ruled out when asking for **no** such switch. In addition, the putative grade-three joint mirror \(8pq+1\) is composite since \(pq\equiv1\bmod3\). Thus a genuine grade-three joint carrier can only be \(q^2\) with \(q=8p+1\); the \(p^2\) option cannot have \(q\mid p-1\).

For \(pq<6757\) and \(q=8p+1\), the only eligible primes below 29 are \(5,11,17,23\) by the mod-3 condition. The pair from 5 has a competing single-row Fermat square anyway. For 11, the cost-two joint mirror \(3917=4\cdot11\cdot89+1\) is prime, so the minimum is not unique. For 17 the row mirror 35 is composite, and for 23 the required \(q=185\) is composite. For \(p=29,q=233\), both 59 and 467 are prime and neither row is Fermat. The cost-one joint mirror is divisible by 3 and the cost-two joint mirror \(27029\) is composite (151·179). A joint square below cost three is impossible since \(233-1=8\cdot29\). Therefore the minimum carrier partition is unique and grade three has exactly the pure free addition of 3 and the mixed replacement by \(233^2\).

The two integer preimages of \(4D=27028\) are \(27553,55106\). The five integer preimages of \(8D=54056\) are \(54289,82659,108578,110212,165318\).

~~~js
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
const D=6757;
if(![29,233,59,467,3917].every(prime) ||
   [2*D+1,4*D+1,8*D+1,35,185,4*29+1,4*233+1].some(prime))throw Error("prime audit");
function phi(n){let t=n,v=n;for(let d=2;d*d<=n;d++)if(n%d===0){v-=v/d;while(n%d===0)n/=d;}if(n>1)v-=v/n;return v;}
for(const [t,L] of [[4,[27553,55106]],[8,[54289,82659,108578,110212,165318]]])
 if(!L.every(v=>phi(v)===t*D))throw Error("fiber audit");
~~~

This gives an actual, fully counted mixed carrier switch while separating it from the automatic empty-row insertion and from [parity reconstruction of candidate flags](https://github.com/eliottcassidy2000/math/commit/5d0c6297be3a34e8c50ff1598c2cfd0a79ade841). The minimality statement fixes the cost-two starting grade and the two separate odd rows; it is not a minimum over all higher-cost supports.
