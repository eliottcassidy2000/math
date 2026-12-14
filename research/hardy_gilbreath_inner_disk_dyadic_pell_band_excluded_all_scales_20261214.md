# The dyadic Pell equation for the inner factor-4 band has no integer solution

The [inner-disk Smith calculation](https://github.com/eliottcassidy2000/math/blob/cb9ecbf6b516c130bba99be939cfee0d99dad1b2/research/gilbreath_inner_disk_four_torsion_wall_and_dyadic_pell_20261214.md) reduces its only possible early inner factor-4 window, for dyadic q≥1024 and integer radius R, to

    (5·2^n+8)^2 − 5R² = −101,     q=2^n.

**There is no solution in integers n≥0, R.** Thus, subject to that Smith calculation, its factor-4 window is absent at every integer radius in the specified dyadic band, not just below the published odd-prime sieve cutoff. This is a statement about this matrix contact, not about the prime sign observer, later disk bands, or Gilbreath's conjecture.

## Reduce to one Pell orbit

Take R>0 and X=5·2^n+8. Put U=9+4√5, a norm-one unit preserving the lattice Z+Z√5. For any solution with X>0, the positive real number X+R√5 has norm −101 and is larger than √101. Divide by a nonnegative power of U so the reduced positive real number lies in [√101,U√101). Its conjugate is −101 divided by itself. Its reduced integer X-coordinate is therefore nonnegative and <91 (use U<18 and √101<10.1). Testing X=0,…,90 gives exactly (X,R)=(12,7),(32,15). Both are in the reduced interval.

On either orbit, X_k≡2·(−1)^k mod 5. Since target X≡3 mod 5, k is odd. In the orbit of (32,15), multiplication by U changes X by 4 mod 8 at each step (R remains odd), so odd k makes X≡4 mod 8. The target X is 0 mod 8 for n≥3. This excludes the second orbit for n≥3; the replay checks n<64 directly. Write α=12+7√5, β=12−7√5 for the first orbit. Its X-coordinate is (αU^k+βU^(−k))/2 and it grows by at least a factor 8 each step. For n≥2 the target X≤7·2^n, while X_k≥12·8^k. Hence n>3k.

## Real logarithms bound the exponent

Use [Matveev's multiplicative bound in Bugeaud–Mignotte–Siksek, Theorem 9.4](https://arxiv.org/pdf/math/0403046#page=16), in the real degree-two field, with three positive numbers α/10, U, 2 and exponents 1,k,−n. The nonzero form is

    Λ = (α/10) U^k 2^(−n) − 1 = (16 − βU^(−k))/(10·2^n),

so 0<Λ<2·2^(−n) because −4<β<0. The primitive polynomial of α/10 is 100T²−240T−101; its positive root is less than 3 and the other root has absolute value <1. Thus its modified height is below 6. For U use 3 (its conjugate is 1/U and log U<3), and for 2 use 2. Since k<n, choose exponent bound n. The real constant 1.4·30^6·3^4.5·4·(1+log 2)·6·3·2 is less than 10^14. This gives

    (n−1) log 2 < 10^14(1+log n).

It fails for n≥10^17: use log 2>1/2 and log 10<3 at the left endpoint, and the derivative of (n−1)/2−10^14(1+log n) is then positive. This proves n<10^17 for any large solution.

## A 64-bit lift on the orbit excludes the whole real bound

Let A=[[9,20],[4,9]], acting on the column (X,R). We have A=I+4B with B≡[[0,1],[1,0]] mod 2. Squaring shows

    A^(2^t)=I+2^(t+2)B_t,  B_t≡B mod 2.

On the first Pell orbit, X is even and R odd. Consequently adding 2^t to k flips bit t+2 of X and preserves its lower bits. At bit precision 2 there is one exponent class modulo 1 (X≡8 mod 4). Inductively, at precision t+3 exactly one of the two lifts of the exponent class makes X≡8 mod 2^(t+3). For n≥64 we must have X≡8 mod 2^64. The executable lift gives the necessary class

    k ≡ 4036040191329484141 (mod 2^62).

Thus n>3k≥12108120573988452423, contradicting the real logarithm bound. The remaining exponents 0≤n<64 are checked exactly. No square roots or numbers of size 2^(10^17) are computed.

The earlier odd-prime sieve's rational shadow is real: for any fixed odd modulus, choose n with 2^(n+1)≡1 modulo it and R≡13/2. At the 2-primary part, 5·4^n+16·2^n+33≡1 mod 8 for n≥2, so it has square roots at every 2-power. Combining these choices by CRT shows that any fixed finite list of congruence moduli for the original equation remains consistent for arbitrarily large n. The decisive extra information is the size bound on the **Pell orbit index**, not a contradiction among fixed local moduli.

## Integer replay

```js
function isqrt(v){
 if(!v)return 0n;
 let x=1n<<BigInt((v.toString(2).length+1)>>1);
 while(true){const y=(x+v/x)>>1n;if(y>=x)return x;x=y;}
}
const seeds=[];
for(let X=0n;X<91n;X++){
 const v=X*X+101n,r=isqrt(v/5n);if(5n*r*r===v)seeds.push([String(X),String(r)]);
}
if(JSON.stringify(seeds)!=='[["12","7"],["32","15"]]')throw Error("seeds");
for(let n=0;n<64;n++){
 const q=1n<<BigInt(n),v=5n*q*q+16n*q+33n,r=isqrt(v);
 if(r*r===v)throw Error("small n "+n);
}
const M=1n<<64n;let x=12n,y=7n,a=9n,b=20n,c=4n,d=9n,k=0n;
for(let t=0;t<62;t++){
 const bit=1n<<BigInt(t+2);
 if((x-8n)&bit){[x,y]=[(a*x+b*y)%M,(c*x+d*y)%M];k+=1n<<BigInt(t);}
 if((x-8n)&((bit<<1n)-1n))throw Error("lift "+t);
 [a,b,c,d]=[(a*a+b*c)%M,(a*b+b*d)%M,(c*a+d*c)%M,(c*b+d*d)%M];
}
if(k!==4036040191329484141n||x!==8n||3n*k<=10n**17n)throw Error("final");
console.log(String(k),String(3n*k));
```
