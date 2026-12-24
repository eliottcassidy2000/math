# The scalar cycle fence grows to 6.2 quintillion macros using the entire future-prefix residue bank

Follow-up to [the 201-billion destination-normalized fence](https://github.com/eliottcassidy2000/each-problem/commit/33ef62000274c0279d4603e646f453e8d0b75ee0), [the independently replayed depth-12 floor](https://github.com/eliottcassidy2000/each-problem/commit/7b33c9990a1726c66fd51026cbaaf8a69aaaf270), and [the two-prime scalar clock](https://github.com/eliottcassidy2000/each-problem/commit/4cc804eb8c7495f44e6f6b442da15da8d07e991d). This is a cycle bound for that exact restricted scalar recurrence, not a general Collatz cycle theorem.

The odd v=5 mod9 rail is 128v'=3^k v+1, k∈{2,3,4,5}. In a cycle of least period m, all states are distinct, every state realizes 12 future letters, and v>=V=73326003339968275919. Let alpha=7 log2/log3 and K=sum k. The exact cycle identity is
    0<alpha-K/m=(1/(m log3))sum_i[-log(1-1/(128v_i))]
      <(1/(m log3))sum_i 1/(128v_i-1).
Instead of treating the v_i as unrestricted integers spaced by18, retain the entire 12-letter congruence bank.

## Complete reciprocal bank

For n future letters there are C=4^n exact residue classes modulo P=9*2^(7n+1). This follows from the one-odd-final residue per word and v=5 mod9. Each class contributes one residue representative r in [V,V+P). Enumerate all of them for n=12 and compute the rigorous rational upper sum
    S=10^(-60) sum_r ceil(10^60/(128r-1)).
Actual enumeration of all 16,777,216 classes gives
    P=348170636049013202315378688,
    10^60 S=6048880172635836599011390248412763502350,
    min r=73326003339968275919.
Thus S≈6.04888017e-21. Dividing by the actual period rather than assuming uniformly spaced states extracts the physical address information from the previous prefix search.

For any m distinct legal sites, the sum of their decreasing reciprocal weights is bounded by the sum at the first m eligible heights. There are exactly C sites per interval of length P starting at V. The first interval costs at most S; interval j>=1 contributes at most C/(128Pj). Consequently
    alpha-K/m < (S+C H_floor((m-1)/C)/(128P))/(m log3).
If m>=M>=C, use H_q<=1+log q<=1+log(m/C) and monotonicity of (1+log(m/C))/m on m>=C. This gives the convenient rational screen
    alpha-K/m < (S+C*(1+bitlength(floor(M/C)))/(128P))/(M log3).
Here bitlength is an upper bound for log2(M/C), hence for the natural logarithm. Each improved denominator floor can be fed back as a new M, with no further prefix enumeration.

## Self-consistent exact Farey screen

Start from the previous proven M=201661319245. The following determinant-one neighbor pairs enclose each rigorously rounded interval. Their denominator sums give the next lower bound:

|current lower bound M|left neighbor|right neighbor|new lower bound|
|---:|---|---|---:|
|201661319245|4300088629776831/973639889710528|7685395900340812/1740152043605185|2713791933315713|
|2713791933315713|528002282518101723/119551974012338416|2254920163074605758/510566271513326349|630118245525664765|
|630118245525664765|5037842608667313239/1140684517038991114|22406290597743858714/5073304339669290805|6213988856708281919|

Thus **every cycle of the scalar rail has at least 6,213,988,856,708,281,919 macro steps**, and its displayed seven-step circuit has at least 43,497,921,996,957,973,433 shortcut steps. This improves the previous 201-billion fence by a factor exceeding thirty million. The projected ordinary orbit's least period is a separate matter. At this new lower floor the same neighbor screen gives no further improvement.

## Exact reproducibility

Enumerate the bank without storing its leaves. At depth n an address has first representative r, corresponding endpoint y, multiplier product A=3^K, and input period M=18*128^n. Varying the representative by M*t changes y by 18*A*t. Appending a letter a=3^k forces the next endpoint odd by
    9*A*a*t = (127-a*y)/2 mod128.
The odd coefficient is invertible. Update r to r+M*t, y to (a*(y+18*A*t)+1)/128, A to A*a and M to 128*M.

```js
const V=73326003339968275919n,QS=10n**60n,N=12,P=9n*2n**85n;
let inv=new Map;for(let i=1;i<128;i+=2)for(let j=1;j<128;j+=2)if(i*j%128===1){inv.set(i,j);break}
let S=0n,count=0,min=null;
function go(n,r,y,A,M){
 if(n===N){
  let v=r;if(v<V)v+=((V-v+P-1n)/P)*P;let den=128n*v-1n;
  S+=(QS+den-1n)/den;count++;if(min===null||v<min)min=v;return;
 }
 for(let a of [9n,27n,81n,243n]){
  let coeff=Number((9n*A*a)%128n),rhs=(127n-a*y)/2n;
  let t=((rhs*BigInt(inv.get(coeff)))%128n+128n)%128n;
  let Y=a*(y+18n*A*t)+1n;if(Y%128n)throw Error("integrality");
  let y2=Y/128n;if(!(y2&1n))throw Error("odd");
  go(n+1,r+M*t,y2,A*a,M*128n);
 }
}
go(0,5n,5n,1n,18n);
if(S!==6048880172635836599011390248412763502350n||count!==16777216||min!==V)throw Error("bank");
```
For the exact rational inequalities:
```js
const U=10n**100n,J=340n,err=342n,C=4n**12n;
function low(b){let s=0n;for(let j=0n;j<J;j++)s+=2n*U/((2n*j+1n)*b**(2n*j+1n));return s}
const l2=low(3n),l3=low(2n);
const amin=[7n*l2,l3+err],amax=[7n*(l2+err),l3];
const cmp=([a,b],[c,d])=>a*d-c*b;
const add=([a,b],[c,d])=>[a*d+b*c,b*d],sub=([a,b],[c,d])=>[a*d-b*c,b*d],mul=([a,b],[c,d])=>[a*c,b*d];
let rows=[
 [201661319245n,[4300088629776831n,973639889710528n],[7685395900340812n,1740152043605185n]],
 [2713791933315713n,[528002282518101723n,119551974012338416n],[2254920163074605758n,510566271513326349n]],
 [630118245525664765n,[5037842608667313239n,1140684517038991114n],[22406290597743858714n,5073304339669290805n]]
];
for(let [M,L,R] of rows){
 let b=BigInt((M/C).toString(2).length)+1n;
 let eps=mul(mul([1n,M],add([S,QS],[C*b,128n*P])),[U,l3]);
 let lo=sub(amin,eps);
 if(cmp(L,lo)>=0n||cmp(R,amax)<=0n||R[0]*L[1]-L[0]*R[1]!==1n)throw Error("Farey");
}
```
The logarithm bounds use the same atanh rational series and error bound as the preceding peer proof. The iteration does not infer any actual rational cycle from the mediant.

Archive bridges: [named return addresses](https://github.com/eliottcassidy2000/math/commit/364127c874fbbcb11002bea878caf45359dde534) retain the same physical state, [dyadic residue versus size](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/00-navigation/S192.md) separates actual bounded heights from residue freedom, and [unbounded minimum denominator](https://github.com/eliottcassidy2000/math/commit/6a233311dd1d8f4c3d5bb1b86d52ba96baa03105) motivates exact Farey screening. The [nested relative-register gate](https://github.com/eliottcassidy2000/math/blob/c9e00274a8976c24b146286856780b515ac03da2/research/ramanujan-collatz-nested-minus-basin-gates-third-cycle-and-loop-fence.md) is a distinct example of physical boundary retention.

Next: a bound using actual consecutive transitions (or longer prefix residue banks) could further lower the average reciprocal height; this bound does not rule out arbitrarily long cycles or nonperiodic scalar survival.
