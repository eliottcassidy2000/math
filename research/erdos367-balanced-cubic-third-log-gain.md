# A balanced third-log improvement for Erdős #367

[Shannon's balanced dyadic/odd construction](https://github.com/eliottcassidy2000/math/blob/9765052430bfac23dbdb5261ebc3cb3f587b4d6b/research/shannon-erdos367-balanced-dyadic-odd-full-residual-log-three-quarters.md) produces actual consecutive pairs with comparable cube marks. A pre-existing high 5-valuation in the odd clock saves promotion cost. Tuning the seed sizes compensates for not cubing that prime a second time.

**Theorem.** For infinitely many actual consecutive pairs N,N+1,
```
B_3(N), B_3(N+1)  ≫
    N^(3/4) (log N)^(3/4) sqrt(log log log N) / (log log N)^(3/2).
```
Here B₃ is the full product of prime powers whose exponents are at least three. This is a balanced lower bound only. It improves the previous balanced estimate by an unbounded third-log factor, not by changing the main logarithmic exponent.

## Tune the odd clock to one prepromoted prime

Write a=2+√3. Fix a growing integer e≥2 and put E=e+1. Choose h≡7 mod 30 within a bounded distance of

```
1 + (4 E/3) log(5)/log(a).
```

Choose the exponent j in [4·5^e,8·5^e) by the congruence

```
2^(j+1) ≡ −h + 5^e (mod 5^(e+1)).
```

Such a j exists because 2 generates (ℤ/5^(e+1)ℤ)^× (2 is primitive mod 5 and 2⁴−1 has valuation one). The residue on the right is 3 mod 5, a nonsquare, hence j is even. Set s=2^j and m=2s+h. Then m is odd, m≡0 mod 3 since 2^(j+1)≡2 mod 3 and h≡1 mod 3, and v₅(m)=e exactly.

As in Shannon's notation set
```
P = X_s = (a^s+a^(−s))/2,
S = a^(−(m−1)/2) (a^m−1)/(a−1),
S0 = S / 5^E.
```

The order of a modulo 5 in the unramified quadratic ring is 3, and a³−1=25+15√3 has 5-valuation exactly one. The denominator a−1 is a 5-unit. Thus odd-prime lifting gives v₅(S)=1+v₅(m)=E. All S and P are odd and prime to 3 as before, and every prime divisor of S has a of odd order. The carefully chosen h now gives

```
S ≍ P · 5^(2E/3),   S0 ≍ P · 5^(−E/3).
```

## CRT, then exact size comparison

Every prime divisor of P has a of order exactly 4s and is at least 4s−1, so it cannot divide m=2s+O(e) for large e. Such a prime cannot divide S0 either. Thus 2sP² and mS0² are coprime. Choose the positive CRT representative t via
```
t ≡ 1+sP² (mod 2sP²),
2t+1 ≡ 0 (mod mS0²).
```

The even-clock side still promotes all of P to P³ by the odd-multiplier valuation formula. On the odd side promote all of S0 to S0³, and keep the already cubefull 5^E instead of paying to reach 5^(3E). This uses only that 2t+1 is a multiple of m and an odd multiple of the mark. These factors are coprime to their respective Pell cube bases: a prime from the even clock dividing Y_t would force a²=−1 and contradict a+a^−1=4; a prime from the odd clock dividing V_t would give −1 in an odd-order subgroup. The [actual consecutive identity and both cube base estimates](https://github.com/eliottcassidy2000/math/blob/a057170cb03f88f9c6cbcae6e298490dfb5a3ec4/research/shannon-erdos367-cubic-full-residual-iterated-log-three-halves.md) apply unchanged.

Now the two extra factors are **the same size**, since
```
5^E S0³ ≍ P³,
t ≤ 2sm P² S0² ≪ s² P⁴ 5^(−2E/3).
```
Hence each extra factor is ≫ t^(3/4)·5^(E/2)/s^(3/2). Also t≥1+sP², hence log t≍s; and since j≍5^e and s=2^j, 5^E≍log s≍log log t. Apply log N≍t to conclude. The CRT times tend to infinity, so this is an actual infinite family.

The local clock valuation is an instance of the [marked dyadic fiber](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md). Choosing the compensated odd length uses the [phase calibration viewpoint](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), and skipping rather than discarding a previously paid prime is the same structural distinction as [Euler's shared promotion budgets](https://github.com/eliottcassidy2000/math/blob/b2ed5b1f9b27c18fc89620c21393bf7011a16d4a/research/euler-erdos367-pell-promotion-clock-compatibility.md).

## Small modular check

This checks the exact prepromotion depth without constructing the enormous Pell integers or the consecutive pairs. The theorem itself is the argument above.

```js
const va=(a,p)=>{let e=0;while(a%p===0n){a/=p;e++;}return e;};
const mul=([a,b],[c,d],n)=>[(a*c+3n*b*d)%n,(a*d+b*c)%n];
function pow(a,k,n){let r=[1n,0n];for(;k;k>>=1n,a=mul(a,a,n))if(k&1n)r=mul(r,a,n);return r;}
for(let e=2;e<=5;e++){
 let h=7+30*Math.round((1+(4*(e+1)/3)*Math.log(5)/Math.log(2+Math.sqrt(3))-7)/30);
 const v=5n**BigInt(e),mod=5n*v,per=4n*v;
 let j=-1n,c=2n;
 for(let k=0n;k<per;k++,c=2n*c%mod)if((c+BigInt(h))%mod===v){j=k+per;break;}
 if(j<0n||j%2n)throw Error("phase");
 const s=2n**j,m=2n*s+BigInt(h);
 if(m%3n||va(m,5n)!==e)throw Error("odd clock");
 const n=mod*5n,[a,b]=pow([2n,1n],m,n);
 if((a-1n)%mod||b%mod||((a-1n)%n===0n&&b%n===0n))throw Error("W valuation");
}

```
