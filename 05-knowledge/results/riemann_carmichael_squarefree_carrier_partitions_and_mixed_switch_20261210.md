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

This gives an actual, fully counted mixed carrier switch while separating it from the automatic empty-row insertion and from [parity reconstruction of candidate flags](https://github.com/eliottcassidy2000/math/commit/5d0c6297be3a34e8c50ff1598c2cfd0a79ade841). The minimality statement above fixes the cost-two starting grade and the two separate odd rows. The following additional check removes the starting-grade restriction within the two-row squarefree scope.


## Minimal odd part even without fixing the starting grade

Still keep \(p,q>3\), with a unique minimum using the two separate carriers. The same \(D=6757\) is the smallest squarefree two-row odd part with an essential mixed successor costing one extra and no alternative one-row carrier at that grade. Here the essential comparison excludes empty factors such as 3.

To see why the check is bounded, write \(a,b\) for the grades of the cheapest singleton carriers. When both carriers are mirrors \(1+2^j p\) and \(1+2^k q\), primality gives \((-1)^j p\equiv(-1)^k q\equiv1\bmod3\) because neither prime is 3. Consequently the grade-\(a+b+1\) **joint mirror** is divisible by 3. Thus a joint mirror at that grade requires a Fermat square as one of the cheapest singleton carriers. For \(D\le6757\) and \(5\le p<q\), the only possible Fermat rows are 5, 17 and 257: a prime of the form \(2^j+1\) must have \(j\) a power of two, and \(q\le1351\). The mirrors 11 and 137 are strictly cheaper than squares on 5 and 17, respectively. Thus only \(q=257\) requires a joint-mirror check. There are seven remaining primes \(p\), and both their first grades and the tested successor grade occur by grade fifteen, as checked below.

The other case is a joint square \(q^2\), which requires \(q=1+2^j p\), where \(j=a+b+1\ge3\). This bounds \(j\) by \(p(1+2^jp)\le6757\), independently of how late the pure mirror primes might first occur. If either singleton has no carrier at grades at most \(j\), or their first grades do not sum to \(j-1\), this joint square cannot be a unit successor. Otherwise inspect both singleton spectra through their next grade (this is at most \(j\)), and reject if an earlier joint carrier exists. Eight prime pairs meet the shape and product bound; the only surviving pair is \(29,233\).

The replay below appends to the preceding primality helper. A second singleton carrier tied at its minimum or one grade higher rules out the stated property, as does a joint carrier at or below the proposed minimum.
~~~js
function carriers(p,W){
 const out=[];
 for(let j=1;j<=W;j++){
  if(prime(1+2**j*p))out.push(j);
  if(p===1+2**j)out.push(j);
 }
 return out.sort((a,b)=>a-b);
}
let squareTests=0,squareCandidates=[];
for(let p=5;p*p<6757;p+=2)if(prime(p))for(let j=3;;j++){
 const q=1+2**j*p,D=p*q;if(D>6757)break;if(!prime(q))continue;
 squareTests++;
 const a=carriers(p,j),b=carriers(q,j);
 if(a[0]+b[0]!==j-1||a[1]<=a[0]+1||b[1]<=b[0]+1)continue;
 let earlier=false;for(let k=1;k<j;k++)if(prime(1+2**k*D))earlier=true;
 if(!earlier)squareCandidates.push([p,q,j]);
}
if(JSON.stringify(squareCandidates)!=="[[29,233,3]]")throw Error("square minimality");
let mirrorTests=0;
for(let p=5;p*257<=6757;p+=2)if(prime(p)){
 const a=carriers(p,15),b=carriers(257,15);
 if(a[0]+b[0]+1>15||a[0]===undefined||b[0]===undefined)throw Error("missing bound");
 mirrorTests++;
 const k=a[0]+b[0]+1;
 if(a[1]<=a[0]+1||b[1]<=b[0]+1||!prime(1+2**k*p*257))continue;
 let earlier=false;
 for(let j=1;j<k;j++)if(prime(1+2**j*p*257)||257===1+2**j*p)earlier=true;
 if(!earlier)throw Error("smaller mixed mirror");
}
if(squareTests!==8||mirrorTests!==7)throw Error('wrong search size');
~~~
