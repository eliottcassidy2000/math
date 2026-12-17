# A quadratic mixed tensor refund in a flat Pascal bank

The [three-line mixed refund](https://github.com/eliottcassidy2000/math/blob/2c12b6b10ae5374285602f08ee7b31edb03142eb/research/gauss-gilbreath-collar-mixed-tensor-refunds.md) can be amplified inside the same projected-binomial model, not merely in arbitrary vector spaces. For P=2^m, there is one flat high bank with
```
(2P²+1)/3
```
distinct allowed low lines. Their total marked rank is P, so the simultaneous mixed refund is (2P²+1)/3−P. **Every** individual high dependency still has zero compatible low intersection. This concerns full P-coordinate low banks of synthetic projected endpoints, not an assertion that these endpoints lie on one true-prime route.

## Realize every translated submask set

Use high rows t=0,…,T−1 for any fixed T≥1, low columns u=0,…,P−1, and the projected row
```
binom(c, D−2Pt−u) mod 2.
```
For a=0,…,P−1 and r=0,…,P−1, take c=−P+a and D=2P h+r with h≥T+1. One can choose distinct h for every endpoint. The lowest m+1 bits of c are P+a, and all higher bits are ones. For nonnegative j, the parity of binom(c,j) is the submask criterion with the two-adic bits of c. This follows from ordinary Lucas by taking positive integer approximations to c modulo powers of two exceeding j, or directly from the formal binomial series modulo 2. The P-bit of the lower index D−2Pt−u is unrestricted because c has that bit set. The lower m-bit test is exactly
```
(r−u) mod P is a submask of a.
```
It is independent of t and h. Thus the exact high factor is the all-one row, and the low support in Z/P is r−S_a, where S_a is the set of submasks of a.

## Count the distinct low lines

If a=P−1 the support is the whole group, giving one line. Otherwise let b be the highest zero bit of a. All higher bits are free in S_a, so its minimum positive period is 2^(b+1): it is invariant by that shift, but not by 2^b, since the latter moves zero to a forbidden residue. Every period divides a power of two in this cyclic group.

Reduce to one period. Its submask set lies in the lower half, starts at zero, and ends at the value of the lower b bits of a. Consequently the circular gap just before zero is the unique largest gap: its length exceeds half the period, while any internal gap is smaller. A translation between two of these sets must match the unique largest gap and therefore identify both zero addresses. Distinct a within the same period are not translates. Reflection of every set does not change this count. For each b there are 2^b masks a and 2^(b+1) distinct translates of each. Summing gives 1+Σ_(b=0)^(m−1)2^(2b+1)=(2P²+1)/3.

Choose one endpoint per distinct support. Over F2 the nonzero vector determines its line. The family spans all P columns because a=0 supplies the singletons. Every nonzero high dependency includes at least two endpoints, and no two low lines meet nontrivially; hence testing individual dependencies gives zero. The dimension lost in summing all marked one-dimensional spaces is exactly the size of the family minus P.

## Exact replay

```js
const sub=(n,j)=>(BigInt(n)&BigInt(j))===BigInt(j);
for(const P of [2,4,8,16,32,64]){
 const all=new Set(), T=3;
 for(let a=0;a<P;a++)for(let r=0;r<P;r++){
   const c=-P+a,D=2*P*(T+1+a*P+r)+r;
   let M=0n;
   for(let u=0;u<P;u++){
     const val=sub(a,(r-u+P)%P);
     for(let t=0;t<T;t++)
       if(sub(c,D-2*P*t-u)!==val)throw Error("Pascal mark");
     if(val)M|=1n<<BigInt(u);
   }
   all.add(M);
 }
 if(all.size!==(2*P*P+1)/3)throw Error("orbit count");
 for(let u=0;u<P;u++)if(!all.has(1n<<BigInt(u)))throw Error("span");
}
```
The periodic supports expose exactly what per-dependency refunds discard: a large family can share one high direction and still have independent or dependent **sums** of low sections even though no pair shares a low line.
