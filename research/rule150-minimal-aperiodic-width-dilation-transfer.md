# Rule 150: a sharp dilation law for the first aperiodic width

Let h(P) be the smallest spatial word width at which the moving language of a nonzero finite Rule 150 seed P is not eventually periodic. Such a width exists by [Gauss's marked three-tile proof](https://github.com/eliottcassidy2000/math/blob/0bcb89eec7945c3687d1d690c0b5eb958d620e7a/research/gauss-rule150-every-finite-seed-eventually-aperiodic-in-word-width.md). Then
```
2h(P)−3 ≤ h(P(X²)) ≤ 2h(P)−1.
```
If an individual width-h(P) aperiodic-occurrence word does not satisfy the local stationary recurrence u_(j−1) XOR u_j XOR u_(j+1)=0 throughout its interior, then the first inequality is equality. The same hypothesis survives the lift. Iterated dyadic dilation therefore gives exact width 2^s(h(P)−3)+3 for every base seed with that hypothesis. This abstracts [Cauchy's {0,S,3S} family](https://github.com/eliottcassidy2000/abstract-structures/blob/cc02486371e057490193b453b6eaa7c580e7308b/abstract-concepts/rule150-dilated-three-pulse-sharp-aperiodic-width.md).

## Proof

Write c for the original impulse row (from seed P) at time t. In the doubled seed orbit row 2t inserts zeros between the c's. Row 2t+1 keeps c_j at position 2j+1 and puts c_(j−1) XOR c_j at 2j. A window of length at most 2h−4 in either row, with either start parity, consequently sees at most h−1 adjacent input symbols. All relevant input languages are eventually periodic, so both subsequences and their merge are eventually periodic. Conversely inserting zeros inside an individual nonzero width-h aperiodic word makes a width-(2h−1) word whose alignment in the even rows is forced by any one bit. This gives the upper bound.

For the strengthened bound define F(u) to interleave the h−1 successive XORs of u with the h−2 interior u-symbols, starting and ending with XORs. This has length 2h−3 and is the even-start window in row 2t+1. It explicitly determines all of u: the interior is visible and the endpoint XORs recover the outer symbols. An odd-start occurrence of F(u) would force the complementary parity of interior recurrence checks; the existing even-start image already satisfies the other parity. Hence a double alignment means F(u) satisfies the stationary recurrence at every interior site. Such a word is a prefix of a 3-periodic solution to the recurrence (including the identically zero one). Its decimated subsequence satisfies the same recurrence and gives precisely u, including both endpoints recovered by the adjacent XOR equations. Thus any nonstationary u produces a nonstationary F(u), and the latter can occur in the odd rows of the doubled seed orbit if and only if u occurs at the corresponding original time. Its individual occurrence is aperiodic, giving equality and preserving the hypothesis for the next doubling.

For a concrete base P=1+X+X³, width three is periodic and width four has the nonstationary witness 1010 (appears at row 14, not row 30; these are the marked high phases at B=4, low residue 2). This recovers width S+3 for S=2^s. The bound concerns spatial words anywhere, not time patterns at a fixed site.


## All three offsets occur

The lower, middle and upper offsets are all genuinely needed. For seeds in binary coefficient notation `1011`, `100101`, and `110000111`, the (original width, doubled width) pairs are respectively (4,5), (4,6), and (4,7). Reversal or a different left/right coefficient convention gives the same minima. To verify without an empirical stopping time, use the [finite four-tile periodicity test](https://github.com/eliottcassidy2000/math/blob/0da173f518a04649b1aabeebe4d663220fa2b615/research/rule150-finite-seed-spatial-language-periodicity-dichotomy.md).
```js
function width(seed){
 const D=seed.toString(2).length-1;
 for(let k=1;;k++){
  let B=1;while(2*B<D+k)B*=2;
  const w=[],mask=(1n<<BigInt(k))-1n;
  function set(x){const s=new Set([0n]);for(let y=x<<BigInt(k-1);y;y>>=1n)s.add(y&mask);return s;}
  for(let t=0,u=seed;t<8*B;t++,u^=u<<1n^u<<2n)w.push((t>=3*B&&t<4*B||t>=7*B)?set(u):null);
  for(let r=0;r<B;r++){const a=w[3*B+r],b=w[7*B+r];if(a.size!==b.size||[...a].some(x=>!b.has(x)))return k;}
 }
}
for(const [s,w] of [["1011",5],["100101",6],["110000111",7]]){
 if(width(BigInt("0b"+s))!==4||width(BigInt("0b"+s.replace(/.(?=.)/g,"$&0")))!==w)throw [s,w];
}
```
