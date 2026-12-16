# Every wall period occurs at cap six on an eventually periodic tape

The [eventually constant cap-six classification](https://github.com/eliottcassidy2000/math/blob/82c6d37f6fb73d3a4807ae38507f9f0779015166/research/gilbreath-eventually-constant-positive-tail-cap-six-exact-periods.md) and the [movable cap-eight pulse](https://github.com/eliottcassidy2000/math/blob/25d402a4f4dc1e617454d4a47705d17b9f8df509/research/gilbreath-single-positive-pulse-wall-clock-and-dyadic-period-test.md) give dyadic clocks. Replacing the constant tail by a periodic tail changes the possible periods from exactly the powers of two to **all positive integers**, already at cap six, with positive even top inputs only 2 and 6. Cap six is sharp for any nonconstant clock. This is a marked-start result, not forced reset or an assertion about prime gaps.

## Decoding the two independent clocks

Write the even top as 2+4b_i, i>=1, with b binary. Let S be the right-neighbor read and D=1+S over F2. The first difference has interior 4 beta_i with beta=Db; the interior remains binary XOR after scaling by 4. Choose the initial odd anchor to be 1 when b_1=0 and 3 when b_1=1, so its first difference lies in {1,3}. The wall bit e, coding heights 1 and 3, then flips exactly on driver 4. Assign beta_0 arbitrarily. With t counting from the first difference,
```
e_t = e_0 + (D^t beta)_0 + beta_0.
```
The increment at time t is (D^t beta)_1, and changing the fictitious beta_0 cancels from the formula.

Suppose b=c+f, with c of odd spatial period q, and f zero after J (J=0 if f vanishes, otherwise f_J=1). Extend c periodically to index 0, and f by zero at index 0. Then beta=Dc+Df. On q-periodic words D is diagonalizable over a splitting field: each S eigenvalue alpha satisfies alpha^q=1, the roots are simple, and D replaces alpha by 1+alpha. The constant component dies in Dc. Let r be the lcm of the multiplicative orders of 1+alpha for active nonconstant S components of c, using r=1 if none. The scalar observation of Dc has exact period r: if shifting by d fixes all scalar outputs, its difference word gives (D^t u)_0=0 for t=0,...,q-1, and the unit diagonal of the Pascal matrix forces all q coordinates of u to vanish.

The finite difference Df still has last nonzero site J if J>0. Its scalar observation has exact period P=2^(1+floor(log2 J)) (P=1 for no splice). If K is the highest power of two <=J, shifting by K changes the Pascal read by a nonzero linear combination of binomial(t,j-K) with highest index J-K. This is nonzero by the same unit-triangular argument. Shifting by 2K fixes it. The sum of the odd-period and power-of-two-period sequences has period exactly rP: if its translate by d is unchanged, the two individual changes must equal a shared constant, which must be zero by summing the first change over its odd period. Thus neither part can hide the other. A single toggle at position 2^(k-1) gives factor 2^k, and no shallower splice gives this factor.

For any desired odd r>1, take a primitive r-th root lambda in an algebraic closure of F2 and set alpha=1+lambda. Let q=ord(alpha), odd. Take c_i=Tr(alpha^i) from F2(alpha) to F2. Its conjugates are distinct, so its S spectrum consists exactly of the conjugates of alpha, all with nonzero coefficient. The D eigenvalues are the conjugates of lambda, all of order r. A constant c gives r=1. This realizes every odd factor, independently of the dyadic splice. Caps <=5 have positive even top entries only 2 or 4; after the first difference the even drivers are 0 or 2. The odd wall then never increases, so eventually stays fixed.

## A finite clock dictionary

For a fixed odd spatial q, the formula uses the multiplicative orders of the *translated* roots 1+alpha of the spatial cycle. It is not the order of alpha itself. For example spatial q=5 gives temporal 15 for every nonconstant binary pattern. Indeed primitive fifth-root alpha gives lambda=1+alpha with polynomial lambda^4+lambda^3+1, in F16, of order 15 (neither order 1, 3 nor 5 fits). Conversely a pure order-5 temporal mode needs spatial order 15: the exchange alpha -> 1+alpha is involutive. Splicing a single toggle at address 8 into a nonconstant 5-periodic tail therefore gives temporal period 240. The input spatial cycle, odd temporal order, and finite Pascal address are three separate data.

This is the same finite-field mechanism as the translated multiplier in a modular multiplication table: here the translation is forced by the XOR operator. It is not a change of coordinates identifying the scalar clock with Collatz, and does not certify a prime-wall crossing.

## Exact replay (JavaScript)

```js
const period=a=>{
  for(let p=1;p<=a.length;p++)
    if(a.length%p===0 && a.every((x,i)=>x===a[i%p])) return p;
};
let checked=0;
for(const q of [1,3,5,7,9,11]){
  const full=(1<<q)-1, D=x=>x^(x>>1)^((x&1)<<(q-1));
  const hist={};
  for(let b=0;b<=full;b++){
    const first=D(b);
    let s=first, z=[];
    do { z.push(s&1); s=D(s); } while(s!==first);
    if(period(z)!==z.length) throw Error("alias");
    hist[z.length]=(hist[z.length]||0)+1;
    if(q>7) continue;
    for(const J of [0,1,2,3,4,7,8]){
      const P=J?2**(1+Math.floor(Math.log2(J))):1, L=P*z.length;
      const a=Array.from({length:L+2},(_,i)=>i===0
        ? ((b&1)?3:1) : 2+4*((b>>((i-1)%q)&1)^Number(i===J)));
      const out=[];
      for(let t=0;t<=L;t++){
        if(t) out.push((a[0]-1)/2);
        for(let i=0;i<a.length-t-1;i++) a[i]=Math.abs(a[i+1]-a[i]);
      }
      if(period(out)!==L) throw Error(JSON.stringify({q,b,J,L}));
      checked++;
    }
  }
  console.log(q,hist);
}
console.log(checked); // 1190 literal absolute-difference checks
```
