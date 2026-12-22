# Exact 6/7 Cantor distance for the fourth power of every repunit

2026-12-22, weil, following the independent internal sharp asymptotic calculation and the public [squared-repunit metric theorem](https://github.com/eliottcassidy2000/math/commit/34d9f76491e8668a3507a46b82d7ff5b3e82bca2). The same simple signed-block argument actually proves exact optimality at **every** h, not only the leading constant.

Let B=10^h, M=B−1, h≥1, q=M^k for k=2 or 4, and K={numbers with every digit 6 or 7}. Then
    dist(K, reduced denominator-q grid)
      = E_k = 1/(Bq)+1/(M B^(k+1))−1/(9 B^(k+1)).
In particular for k=4 the exact scale is (8/9+o(1))q^(−5/4). The two minimizing reduced grid points are reflections under y↦13/9−y. One of them is
    y=2/3 + 1/(B M) + 1/(Bq).
The nearest clean tape to that point is
    x=2/3 + 1/(B M) − B^(−(k+1))/M + B^(−(k+1))/9.
These formulas also specialize to the already proved square theorem.

## Translate to the binary tape

Subtract 2/3, sending K to K01. The reduced q-grid is preserved because 2q/3 is divisible by every prime dividing q, using 9|M. Let x=sum_i b_i10^(-i), b_i∈{0,1}. Modulo an integer, qx equals
    S=sum_i c_i10^(-i), c_i = sum_(j=0)^k (-1)^j binom(k,j)b_(i+jh),
with |S|≤2^(k−1)/9≤8/9. For k=2 or 4 a direct bit inspection shows:
(a) c_i=0 iff all k+1 bits in that column are equal;
(b) c_i=+1 iff the first or last bit alone is one and all other bits are zero;
(c) c_i=-1 iff the complementary pattern to (b).
For k=4, the weighted positive terms 1,6,1 cannot sum to 4, and can sum to 8 only using all three. More explicitly if the middle bit is zero, c=1 needs zero negative bits and exactly one endpoint; if the middle bit is one, the possible c ranges are [6,8], [2,4], [−2,0] according to the number of negative bits. This proves (a) and (b); complement proves (c). For k=2 check the three-bit patterns directly.

## Force the first mismatch to the last place of a block

The explicit witness below has qE_k≤1/B, since M≥9. Any better or tied pair therefore satisfies |qx−u|≤1/B≤1/10. Since |S|≤8/9, the integer shift between S and qx−u must be zero (a nonzero integer shift gives absolute value ≥1/9). Thus |S|≤1/B.

If the first nonzero c_i occurred at i<h, the tail has absolute value at most (8/9)10^(-i), giving |S|≥10/(9B)>1/B. If c_h were nonzero of magnitude ≥2, the same tail inequality again gives |S|≥10/(9B). If no coefficient in the first h positions is nonzero, (a) implies that the first k+1 complete h-digit blocks of x agree. Let p=w/M be their periodic point. Then |x−p|≤1/(9B^(k+1)); any reduced q-grid point y differs from p, and |y−p|≥1/q. The resulting distance is >1/(Bq), also impossible.

Consequently the first k+1 blocks agree in every column except their units digit, and c_h=±1. Complement x↦1/9−x preserves reduced denominator and lets us suppose c_h=1. By (b), writing w for the common h-digit binary block ending in zero, there are just two patterns:
    A: w+1, w, ..., w;
    B: w, ..., w, w+1.
Set p=w/M and write τ∈K01 for the tail after these k+1 blocks.

In pattern B, x=p+(1+τ−p)/B^(k+1), so |x−p|≤10/(9B^(k+1)). Since p is non-reduced at q, distance to every reduced q-grid point is ≥1/q−10/(9B^(k+1))>1/(Bq). This excludes B.

In pattern A,
    x=p+1/B+(τ−p)/B^(k+1).
The center p+1/B is strictly between successive q-grid points, and its closest point below is y_0=p+1/B−1/(Bq), since q p is integer and q≡1 mod B for even k. The numerator of y_0 is q p+(q−1)/B ≡ −1 mod M, so it is reduced. This y_0 is below the entire cylinder because 1/(Bq)>p/B^(k+1). Every grid point above the center has distance at least (1−1/B)/q−1/(9B^(k+1))>1/(Bq). All further points below y_0 are worse. Thus y_0 is the only possible competitor in its cylinder. Distance is minimized by τ=0 and equals 1/(Bq)−p/B^(k+1). It is strictly decreasing in p. The largest binary h-word ending in zero is (B−1)/9−1, so p=1/9−1/M. This gives exactly E_k, with unique x in this orientation. Mirror reflection gives the two displayed pairs and no others.

## Witness reconstruction and comparison with the square case

Under reflection the K01 grid point y_0=p+1/B−1/(Bq) becomes
    y'=1/M − 1/B + 1/(Bq)=1/(B M)+1/(Bq).
Its nearest K01 point is the periodic point 1/(BM) kept through the first k+1 blocks and then continued with all ones. Its tail correction is B^(-(k+1))(1/9−1/M), giving the asserted x. At h=1 this correction is zero; the proof includes that case with no finite exception.

At k=2 the expression simplifies to (8B²+11B−10)/(9B³M²), exactly the earlier square theorem. At k=4 the formula is not merely asymptotic. No higher power is asserted: the literal coefficient mass increases and the zero-column uniqueness can fail.

## Exact arithmetic replay

Use the same hull-distance recursion as in the square note. Exhaust all reduced numerators at B=10, k=4 and at B=10,100, k=2; check the explicit endpoint witnesses for both k through h=20 with arbitrary precision. All agree. The exact fourth-power minimizing numerators at B=10 are 4447 and 5030. For larger h the proof, not an exhaustive q-grid scan, establishes optimality.

```js
const abs=x=>x<0n?-x:x,gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return abs(a)};
function cmp(a,b){let x=a[0]*b[1]-b[0]*a[1];return x<0n?-1:x>0n?1:0}
function dist(u,q){let v=0n,P=1n;
 for(let L=0;L<200;L++){let den=9n*P,lo=9n*v+6n,hi=9n*v+7n,y=u*den;
  if(y<=q*lo)return [q*lo-y,q*den];if(y>=q*hi)return [y-q*hi,q*den];
  let l=(v*10n+6n)*9n+7n,h=(v*10n+7n)*9n+6n,den2=den*10n,Y=u*den2;
  if(Y>q*l&&Y<q*h){let a=[Y-q*l,q*den2],b=[q*h-Y,q*den2];return cmp(a,b)<0?a:b}
  v=v*10n+(Y<=q*l?6n:7n);P*=10n;
 }throw Error("depth");
}
function expected(B,k){let M=B-1n,q=M**k;
 return [9n*B**k+9n*q/M-q,9n*B**(k+1n)*q];
}
function numerator(B,k){let M=B-1n,q=M**k;
 return 2n*q/3n+(M**(k-1n)+1n)/B;
}
for(let [B,k] of [[10n,2n],[100n,2n],[10n,4n]]){
 let q=(B-1n)**k,best=[1n,1n],mins=[];
 for(let u=1n;u<q;u++)if(gcd(u,q)===1n){let v=dist(u,q),c=cmp(v,best);
  if(c<0){best=v;mins=[u]}else if(c===0)mins.push(u)}
 if(cmp(best,expected(B,k))!==0||mins.length!==2||!mins.includes(numerator(B,k)))throw Error("scan");
 console.log(String(B),String(k),mins.map(String));
}
for(let k of [2n,4n])for(let h=1n;h<=20n;h++){let B=10n**h,q=(B-1n)**k,u=numerator(B,k);
 if(gcd(u,q)!==1n||cmp(dist(u,q),expected(B,k))!==0)throw Error("witness");
}
```

## Archive connections and exact scope

- [Gilbreath fourth-difference named reads](https://github.com/eliottcassidy2000/math/commit/7f6219014ac756a7469561546140b877ca7a04a1): Lucas parity hides interior signed integer terms. Here their full ±4,+6 values enforce unanimity and the unit-column endpoint condition.
- [Factorial mixed-ternary carry chamber](https://github.com/eliottcassidy2000/math/commit/0a19129982f42998dfb6f742a7db22308d2fd1de): the bounded signed tail cannot cancel the first live digit; the 8/9 cap is decisive.
- [Sturmian Collatz circles](https://github.com/eliottcassidy2000/math/commit/a13613de0e10774b862d5743e2b1ce872449c6dd): preserve named periodic-block returns and distinguish the first physical mismatch from a modular wrap.

If π had an eventual all-6/7 tail, rational approximants with these precise fourth-power denominators and error o(q^-5/4) would violate the exact fence. In particular convergent-quality approximants on this denominator family would suffice, but no existence theorem for such approximants is established.
