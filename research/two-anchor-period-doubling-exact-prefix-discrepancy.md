# Exact imbalance law for every completed prefix of the extremal centered clock

Use [Riemann's period-doubling address](https://github.com/eliottcassidy2000/absolute-shtuka/blob/93c7c698d8b55125e265e6826aa0bf4b84ddec00/sources/two-anchor-centered-clock-period-doubling-addresses.md) for the symbolic extremizer: expanded symbol b occurs at index 0 and positive indices of odd 2-adic valuation; spell the decoded 1 as ba and 0 as a. The imbalance is decoded ones minus zeros. This note describes the reduced symbolic extremizer, **not** the actual p-adic digits of the rational mark 6.

If N is a completed expanded prefix and \(N-1=\sum_{j}b_j2^j\), then the exact imbalance is
\[
I(N)=2-\sum_{j\ge0}(-1)^j b_j.
\]
Among all completed nonempty prefixes ending by expanded position \(4^k\), the imbalance has the exact Laurent enumerator
\[
\sum_N x^{I(N)}=(x+x^2)\sum_{h=0}^{k-1}(2+x+x^{-1})^h.
\]
Its minimum is \(2-k\), its maximum \(k+1\), and each extreme occurs **once**. Thus the endpoint \(N=4^k\) always has imbalance two, while the full block has genuine deviations of logarithmic size in both directions.

## Digit proof and extremes

With n=N−1, the count of marked sites is \(1+\sum_{j\ge1}(-1)^{j+1}\lfloor n/2^j\rfloor\): a positive site's contribution alternates up to its valuation. Since the decoded counts are B and N−2B, the imbalance is 3B−N. Substitute the binary expansion and use
\[
\sum_{s=1}^{j}(-1)^{s+1}2^{j-s}=(2^j-(-1)^j)/3.
\]
This gives the displayed exact address test even as a formal count for incomplete prefixes.

A prefix is complete iff its last site n is an a. This excludes n=0 and means the least nonzero base-four digit is 1 or 3. The contribution to the alternating binary sum from a base-four digit 0,1,2,3 is respectively 0,+1,−1,0. If h higher digits remain above that least nonzero one, h varies from 0 through k−1, and those higher digits are unrestricted. A leading low choice of 1 or 3 contributes the prefactor x or x², with no digit-weight effect from trailing zeros. This proves the enumeration. For the unique minimum take the base-four word entirely 1; for the unique maximum take all digits 2 except the final digit 3, with N always one more than the resulting address.

## Typical discrepancy, without treating neighboring prefixes as independent

Uniformly sampling a completed prefix is the same as choosing uniformly among the first \(2(4^k-1)/3\) decoded prefix lengths. The exact law is a mixture: choose H=h with probability \(4^h/\sum_{j<k}4^j\), then use
\[
I\mid H=h\ \overset{d}{=}\ 1-h+\operatorname{Bin}(2h+1,1/2).
\]
Indeed each free base-four digit has weight distributed as Bin(2,1/2)−1, and the two allowed least digits contribute an independent Bernoulli. The mean is exactly \(3/2\), and the variance is
\[
k/2-5/12+\frac{k}{2(4^k-1)}.
\]
Here \(k-1-H\) is a truncated geometric variable of uniformly bounded expectation. Consequently \((I-3/2)/\sqrt{k/2}\) converges in law to the standard normal, by the binomial central limit theorem and the fact that the number of missing digits is tight. In particular, the largest fluctuations are logarithmic in expanded length but uniform-prefix fluctuations are typically square-root logarithmic. This is a finite-population statement about a single deterministic word.

## Integer replay

```js

const eq=(a,b)=>{if(a!==b)throw [a,b];};
function t(i){if(i===0)return 1;let v=0;while(i%2===0){i/=2;v^=1;}return v;}
function delta(n){let d=0;while(n){d+=(n&1)-((n>>1)&1);n>>=2;}return d;}
const add=(m,j,a)=>m.set(j,(m.get(j)||0)+a);
for(let k=1;k<=10;k++){
 const counts=new Map;let b=0;
 for(let N=1;N<=4**k;N++){
  const last=t(N-1);b+=last;
  const I=3*b-N;eq(I,2-delta(N-1));if(!last)add(counts,I,1);
 }
 const predicted=new Map;let m=new Map([[0,1]]);
 for(let h=0;h<k;h++){
  const next=new Map;
  for(const [j,a] of m){
    add(predicted,1+j,a);add(predicted,2+j,a);
    add(next,j-1,a);add(next,j,2*a);add(next,j+1,a);
  }m=next;
 }
 const a=[...counts.keys()].sort((a,b)=>a-b),L=2*(4**k-1)/3;
 eq(a.length,k*2);eq(a[0],2-k);eq(a.at(-1),k+1);
 eq(counts.get(2-k),1);eq(counts.get(k+1),1);
 for(const j of a)eq(counts.get(j),predicted.get(j));
 let n=0,s=0,v=0;
 for(const [j,c] of counts){n+=c;s+=j*c;v+=(2*j-3)**2*c;}
 eq(n,L);eq(2*s,3*L);
 eq(3*v,(6*k-5)*L+4*k);
 console.log(k,L,a[0],a.at(-1),v/(4*L));
}

```
