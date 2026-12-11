# The stopping-address prefactor is a centered overshoot tail

**Proved for the stopping-address bank of the Chan–Pak physical +2 pairs.**
The known order of the first-descent count has a phase-dependent leading
constant. It is the overshoot tail for a *centered* binary walk. At every
new record low of the fractional part of q log_3(2), the exact count is
binom(q,floor(q log_3(2)))/q, and this equality fails at every other q.

## 1. An exact identity for the stopping words

Put a=log_3(2), m_n=floor(an), delta_n=an−m_n, and let f_n count binary
words whose excess (#ones−a·length) first becomes negative at step n.
Every such word has exactly m_n ones: the last letter is zero, of size
−a, so the final excess lies in [−a,0). The only case of overshoot a is
the single zero at n=1. Let F(z,u) be the generating series for these
first-negative words with weight z^length u^#ones. Let

    N(z,u) = sum_(n≥1, m<an) binom(n,m) z^n u^m / n.

Then N=−log(1−F). Here is a direct circular-word proof. Extend a circular
word of strictly negative total drift into a two-sided repetition. Mark
its record-low positions, meaning those strictly below all earlier
positions. It suffices to compare the preceding full period, since
earlier periods start higher by a fixed positive amount. Marks exist:
the lowest point among one set of consecutive period endpoints is a
record for the copies further back, and successively smaller levels are
attained as the path moves forward. Equivalently in any period choose
the first position attaining its minimum; all points in that period
earlier than it are higher (nonempty displacements are never zero by
irrationality), and shifting points in former periods into that period
only lowers them. The marks are periodic, and the words between
successive marks are exactly first-negative words.

Conversely a circular concatenation of first-negative words has record
marks exactly at the joins: their heights strictly decrease, while each
interior walk stays above its starting mark. Thus the negative circular
words correspond to circular lists of first-negative words. If a
primitive circular object is repeated e times, its linear representatives
on the word side contribute 1/e after weighting by the reciprocal of
the number of letters. On the list side they contribute the same 1/e
using the reciprocal of the number of factors: all symmetries preserve
the intrinsic marks. This proves N=sum_(j≥1) F^j/j coefficientwise.

Differentiate in z and take the coefficient at (n,m_n). In the
convolution, only the largest allowed weight of each factor can sum to
m_n, and their weights sum correctly exactly when delta_j<delta_n.
Therefore the following recurrence is exact:

    n f_n = binom(n,m_n)
            − sum_(1≤j<n, delta_j<delta_n) f_j binom(n−j,m_(n−j)).

At a new low of delta_n the sum is empty. Otherwise, let j be the first
index with delta_j<delta_n. It is a new low and thus f_j>0, so the
inequality from the binomial ceiling is strict. The first record indices
are 1, 2, 5, 8, 27, 46, 65 and 149. There are infinitely many: the
fractional parts of multiples of irrational a approach zero.

## 2. The exact leading factor, uniformly on the allowed phases

Let a Bernoulli(a) walk use the same excess, so its increments have mean
zero. Let O be the positive overshoot at the first negative step, and
write Psi(t)=Pr(O≥t). The walk does eventually go negative almost surely:
stop upon exiting [0,L). The exit is almost surely finite (uniform runs
of zeros suffice), the stopped excess is bounded, and the zero-mean
martingale bounds the probability of an upper exit by a/(L+a). Let L
grow. At phase t<a, Psi(t)≥1−a, from a first-step zero alone.

Set

    P_n = f_n a^m_n (1−a)^(n−m_n),
    U_n = binom(n,m_n) a^m_n (1−a)^(n−m_n).

Then n P_n = U_n−sum_(j<n,delta_j<delta_n) P_j U_(n−j).
Stirling gives U_n=(2 pi a(1−a)n)^(-1/2)(1+O(1/n)), uniformly since
|m_n−an|≤1. Hence P_n≪n^(-3/2). Divide by U_n and replace each ratio
U_(n−j)/U_n by 1, extending the sum to all j:

- At j≤n/2 the ratio differs from 1 by O((j+1)/n). Summing against
  P_j≪j^(-3/2) gives O(n^(-1/2)).
- At n/2<j<n use P_j≪n^(-3/2) and ratio ≪sqrt(n/(n−j)); again the error
  is O(n^(-1/2)).
- Extending past n contributes only O(n^(-1/2)).

Because O=delta_j with probability P_j, we get, uniformly along the phases,

    n f_n / binom(n,m_n) = Psi(delta_n) + O(n^(-1/2)).

Thus if rho=a/(1−a) and H_2 is binary entropy,

    f_n = 2^(n H_2(a)) rho^delta_n / sqrt(2 pi a(1−a) n³)
          · (Psi(delta_n)+O(n^(-1/2))).

On every admissible n>1 this is a relative estimate, since delta_n<a
and Psi≥1−a. The function Psi is a tail of an atomic law, not a constant
or a smooth periodic correction. As the phase tends to zero its limit
is 1. A phase strictly larger than a admits no first-descent word,
as is also visible in the floor-jump criterion.

## 3. Transfer to the physical switch

In the [complete fixed-order dyadic address bank](https://github.com/eliottcassidy2000/math/commit/89734baf98b5050a36e45802d7a72bdd06ed5f6d),
take any interior normalized height band and a depth D≥q≥4 in the
proven budget. In a menu containing one pair per odd address, exactly
2^(D−q) f_q addresses give first descent q at the chosen slow endpoint.
This applies to either orientation: adding or subtracting two just
translates the odd addresses. Counting from *all* 2^(D−1) odd
addresses, the fraction for that orientation is 2^(1−q) f_q. If only
the 2^(D−2) addresses with that orientation are counted in the
denominator, the fraction is twice as large. This is a statement about
the prescribed finite menu and large counts, not the global
distribution of stopping times over all tournaments or all integers.

## Exact replay

Independently count surviving words by their prefix weights, then compare
the exact recurrence and the record criterion. The replay uses only
integer powers of 2 and 3 to compare phases and determine floor values.

```js
const max=180, flo=[0], pow3=[1n], b=[Array(max+1).fill(0n)], good=[0n], rec=[];
for(let i=1;i<=max;i++)pow3[i]=pow3[i-1]*3n;
for(let q=1,j=0;q<=max;q++){
 const P=1n<<BigInt(q);
 while(pow3[j+1]<P)j++;
 flo[q]=j;
}
let r=0;
for(let q=1;q<=max;q++){
 if(!r||(1n<<BigInt(q))*pow3[flo[r]]<(1n<<BigInt(r))*pow3[flo[q]]){r=q;rec.push(q);}
 b[q]=Array(max+1).fill(0n);b[q][0]=0n;
 for(let k=flo[q]+1;k<=q;k++)b[q][k]=(q===1?(k===1?1n:0n):b[q-1][k]+b[q-1][k-1]);
 good[q]=q===1?1n:b[q-1][flo[q]];
}
const B=(n,j)=>{if(j<0||j>n)return 0n;let x=1n;for(let i=1;i<=j;i++)x=x*BigInt(n-i+1)/BigInt(i);return x;};
let checks=0;
for(let n=1;n<=max;n++){
 let v=B(n,flo[n]);
 if(BigInt(n)*good[n]>v||(BigInt(n)*good[n]===v)!==rec.includes(n))throw Error(["record",n]);
 // F'(z) = (1-F)N'(z) on the minimal-defect row.
 let r=v;
 for(let j=1;j<n;j++)if(flo[j]+flo[n-j]===flo[n])r-=good[j]*B(n-j,flo[n-j]);
 if(r!==BigInt(n)*good[n])throw Error(["formal derivative",n,r,good[n]]);
 checks+=n;
}
console.log({record:rec,first20:good.slice(1,21).map(String),checks});
```
