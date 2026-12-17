# The first mod-5 cancellation digit on the genuine 29-word is frozen; the next is not

Use the actual length-29 marked Pell ray from [the double-square witness](https://github.com/eliottcassidy2000/math/blob/c74655fc7a8e139b36f6f024be985fb664aa43ac/research/collatz-twenty-odd-second-cooling-sharp-29-double-square.md):
[
X^2-KY^2=N,quad K=20945872230,quad N=4837154307850,quad X=32768c.
]
The raw local chord calculation [gives two disks](https://github.com/eliottcassidy2000/math/blob/6c212b57cfe0f459f5b353519df6b61d4c9fa11a/research/ramanujan-collatz-twenty-odd-complete-five-adic-endpoint-screen.md), c/5=±1 mod 5, with Haar mass 1/6 before the Pell restriction. On any one oriented genuine ray there is only one of these signs. It cannot alternate with the cooling class along the same ray.

Indeed 5 divides X, and reduction mod 25 then forces 5|Y because v₅(K)=1 and 25|N. Set x=X/5, y=Y/5. The fundamental norm-one unit (U,V) is (1,1) mod 5 and (16,6) mod 25. Thus x is fixed mod 5 under the unit and y advances by x. The unit leaves c/5=x/32768 fixed mod 5; simultaneous sign reversal swaps the two raw signs. As N/25 is a unit mod 5, x is nonzero.

The next digit of x is different. Starting at exponent zero with (x₀,y₀), iterating gives
[
x_k=x_0+5{k(3x_0+y_0)+x_0\binom{k}{2}}\pmod{25}.
]
Thus its five exponent phases give **three next-digit values**, with multiplicities 1,2,2. The marked progression advances by 24576 (or 49152 with cooling length fixed), coprime to 5, so all five phases do occur there. The digit of c/5 is an invertible rescaling of x.

## Visibility at the two proposed character primes

The actual norm-one unit has exact orders **65536 at 65537** and **585 at 8191**. Both norms are units, so the full signed pair (X,Y) has the unit's order at either prime. Consequently:

* At 65537, **even the full signed pair** on either marked cooling branch cannot restrict the five next-digit phases: holding it fixed leaves an exponent progression of step lcm(49152,65536), coprime to 5.
* At 8191 the **full signed pair** does determine the exponent mod 5 and hence the next digit, since 5 divides 585. This says nothing yet about whether an individual coordinate, its square, or the calibrated branch character distinguishes them. The [quadratic read calculation](https://github.com/eliottcassidy2000/math/blob/900651295407af7ccaae600691ef85b5993e3151/research/collatz-cooling-characters-65537-and-8191-robust-joint-read.md#cross-prime-calibration-and-an-arithmetic-checksum) addresses a different target.

This is a marked-orbit comparison, not a claim about density of successful joins or about a character borrowed from a different Pell norm.

```js
const K=20945872230n,N=4837154307850n;
let a0=144895n;
while((a0+1n)**2n<=K)a0++;
while(a0*a0>K)a0--;
let m=0n,d=1n,a=a0,A=1n,B=0n,C=0n,E=1n,U,V,n=0;
for(;;){
 let u=a*A+B,v=a*C+E;[A,B]=[u,A];[C,E]=[v,C];n++;
 if(u*u-K*v*v===1n){U=u;V=v;break;}
 m=d*a-m;d=(K-m*m)/d;a=(a0+m)/d;
}
if(n!==11314||U%25n!==16n||V%25n!==6n)throw Error("unit");
function order(p){
 let a=U%p,b=V%p,x=1n,y=0n,j=0;
 do{[x,y]=[(a*x+K*b*y)%p,(b*x+a*y)%p];j++;}while(x!==1n||y!==0n);
 return j;
}
if(N%25n||N/25n%5n===0n||K%25n!==5n||! (N%65537n)||! (N%8191n)||
 order(65537n)!==65536||order(8191n)!==585)throw Error("phase");
```
