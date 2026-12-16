# Keeping the cross term recovers the dyadic Pell phase, with one exception

The [square observer](https://github.com/eliottcassidy2000/math/blob/85a27c8e4d1b727cd44f56351ea9a180b832dc77/research/collatz-pell-square-observer-eightfold-dyadic-period-loss.md) can lose a factor of eight. Consider instead the single marked tensor Q(v)=(x²,xy,y²) mod 2^a, for v=(x,y) primitive. For a≥5 it has exactly the full first-return period in sectors 2 and 6. In sector 3 it has the full period on mixed parity and exactly half on odd/odd. At odd/odd the missing bit is recovered by x² modulo 2^(a+1). This is a statement about a deterministic root-phase read, not a new Collatz join.

**Fiber calculation.** If Q(w)=Q(v), choose an odd coordinate of v, say x. The same coordinate of w is odd. Put t=w_x/x in the residue ring. The square forces t²=1 and the cross term gives w=t v since t=t^(-1). Conversely all such scalar multiples have the same read. At modulus 2^a there are four such scalars (±1 and ±(1+2^(a−1))); this is the entire alias mechanism for primitive vectors.

**Check the halfway shift.** The full vector period is a power of two, by the [dyadic phase law](https://github.com/eliottcassidy2000/math/blob/132d033f2f979072c07a959d4d32e5d291eb6ad7/research/collatz-square-spill-primitive-dyadic-pell-periods.md). The stabilizer of the quadratic tensor is a subgroup of the cyclic time group, because equality is preserved by applying M⊗M. Any proper period divides the halfway shift.
- In sectors 2 and 6, the halfway shift adds 2^(a−1) to y if x is odd, and to x otherwise. In either case it leaves an odd coordinate fixed. The valuation proof uses that at 2^j for j≥2 the lower off-diagonal has valuation j+1, the upper j+2 and the diagonal increment 2j+2 (square the matrix to induct). For x odd take j=a−2, and for x even take j=a−3. No scalar fixing the odd coordinate can change the other coordinate.
- In sector 3, at the halfway shift M^(2^(a−2))=I+2^(a−1)S modulo 2^a, where S swaps coordinates. This starts at M^4−I=[[96,168],[56,96]], then follows by squaring. On mixed parity it changes only the even coordinate. On odd/odd the shift is exactly (1+2^(a−1))v. The quarter shift adds 2^(a−2) times an odd number to each coordinate (use M^4 and square for higher powers); squaring the first coordinate changes it by valuation a−1. Thus no further halving of the period is possible. At the halfway shift, squaring the odd first coordinate changes it by 2^a modulo 2^(a+1); this separates the two times. The higher-precision square itself is well defined on the original root residue mod 2^a.

This is the exact role of the off-diagonal entry: it collapses two separately lost coordinate phases to scalar ambiguity only. It mirrors the user’s relational second-moment approach without conflating scalar equality with orbit equality.

```js
let n=0;
for(const [d,u,v] of [[2,3,2],[3,2,1],[6,5,2]])for(let a=5;a<=9;a++){
 const q=2**a;
 for(let x=0;x<16;x++)for(let y=0;y<16;y++)if((x|y)&1){
  let U=x,V=y,j=0,f=0,g=0;
  do{
    [U,V]=[(u*U+d*v*V)%q,(v*U+u*V)%q];j++;
    if((U*U-x*x)%q||(V*V-y*y)%q||(U*V-x*y)%q)continue;
    f ||=j;
    if((U*U-x*x)%(2*q)===0)g ||=j;
  }while(U!==x||V!==y);
  if(f!==(d===3&&(x&y&1)?j/2:j)||g!==j)throw Error("replay");
  n++;
 }
}
if(n!==2880)throw Error("count");
```
