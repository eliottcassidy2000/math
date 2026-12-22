# Exact cubic repunit grid distance: the first mismatch occurs one block later

Let B=10^h, M=B−1, h>=1, q=M^3, and K be the decimal Cantor set using digits 6 and 7. Then the exact minimum distance over reduced numerators is

    E_3 = (17B^3+3B^2−21B+10)/(9 B^5 q)
        = (2/B^2−2/B^4+1/B^5−q/(9B^5))/q.

The leading constant is **17/9**, at scale q^(-5/3), rather than the squared and fourth-power scale q^(-1−1/k). There are exactly two minimizers, related by reflection y↦13/9−y. In one orientation they are the grid point and its nearest clean tape

    y = 2/3 + (q+1)/(Bq),
    x = 2/3 + 1/B + 1/B^4 + 1/B^5 + 1/(9B^5).

For h=1, the two numerators are 494,559 and the distance is 19/729000. For h=2, the numerators are 656569,744974 and the distance is 189199/970299000000000. Unlike the even powers, the cubic filter's zero columns are palindromic rather than constant: this forces an additional overlapping observation.

## Proof

Subtract 2/3, so x is a binary decimal tape. This preserves denominator reduction because 2q/3 is divisible by every prime factor of q (9 divides M). Write

    S = Σ c_i 10^(-i),
    c_i = b_i − 3b_(i+h) + 3b_(i+2h) − b_(i+3h).

For q=(B−1)^3, S≡−qx mod1, and |S|<=4/9. The witness exhibited below has qE_3<2/B^2 (since 2B−1>0 and q>0). Thus for a better or tied pair the actual distance |qx−u|<=2/B^2<=.02 forces S to equal the appropriately signed real residual, with no integer shift. If the first nonzero coefficient were before position 2h, the geometric tail bound gives |S|>=(5/9)·10^(-(2h−1))=50/(9B²)>2/B². If the coefficient at 2h has magnitude at least 3 we also obtain |S|>=(3−4/9)/B²>2/B².

Now c_i=0 iff the outer pair and inner pair of the four observed bits are each equal. By the first h zero coefficients the first four B-blocks are A,C,C,A. The next h−1 zero coefficients compare the second through fifth blocks and force A=C in all but the units column and the fifth block agrees with C in those columns. If A=C entirely, the first four blocks agree with the periodic point p=A/M. Then |x−p|<=1/(9B^4), while every reduced q-grid point differs from p by at least 1/q, impossible for an alleged minimizer because q|x−y|>=1−q/(9B^4)>2/B².

Hence A,C differ in their units bit. Reflect the binary tape by x↦1/9−x if necessary, preserving reduced denominator since q/9 divisible by every prime dividing q. Take A=w+1, C=w, with w a binary block ending in zero. The final signed coefficient at 2h is then 3−D, where D is the final bit of the fifth block. The magnitude bound forces D=1. Thus the *only* possibly optimal first five blocks are

    w+1, w, w, w+1, w+1,

or their complements. Put p=w/M and let τ∈K_01 be the tail after those five blocks. Then

    x = p + 1/B + 1/B^4 + 1/B^5 + (τ−p)/B^5,
    qx = qp + B²−3B+3 − 2/B² + 2/B^4 − 1/B^5
         + q(τ−p)/B^5.

Here qp is integral. For all allowed p,τ the remainder after qp+B²−3B+3 is strictly negative, of magnitude <1/2 (use |τ−p|<=1/9, q<B³, B>=10). So the sole closest grid point in each cylinder is the next one above:

    y_p = p + (B²−3B+3)/q.

Its numerator is 1 modulo M and it is reduced. The distance is minimized uniquely at the largest τ=1/9 and smallest p=0. Substituting yields the displayed formula and witness. Reflection produces precisely the other pair. This proves global optimality for every h, including h=1 without special treatment.

## Exact replay
The finite hull recursion below checks both smallest grids exhaustively and reconstructs the exact endpoint on each of h=1,...,20 at arbitrary precision.

```js
const abs=x=>x<0n?-x:x,gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return abs(a)};
function cmp(a,b){let x=a[0]*b[1]-b[0]*a[1];return x<0n?-1:x>0n?1:0}
function dist(u,q){let v=0n,P=1n;
 for(let L=0;L<500;L++){let den=9n*P,lo=9n*v+6n,hi=9n*v+7n,y=u*den;
  if(y<=q*lo)return [q*lo-y,q*den,v,P,"lo"];if(y>=q*hi)return [y-q*hi,q*den,v,P,"hi"];
  let l=(v*10n+6n)*9n+7n,h=(v*10n+7n)*9n+6n,den2=den*10n,Y=u*den2;
  if(Y>q*l&&Y<q*h){let a=[Y-q*l,q*den2,v*10n+6n,P*10n,"hi"],b=[q*h-Y,q*den2,v*10n+7n,P*10n,"lo"];return cmp(a,b)<0?a:b}
  v=v*10n+(Y<=q*l?6n:7n);P*=10n;
 }throw Error("depth");
}
for(let h of [1n,2n]){
 let B=10n**h,q=(B-1n)**3n,best=[1n,1n],mins=[];
 for(let u=1n;u<q;u++)if(gcd(u,q)===1n){
  let v=dist(u,q),c=cmp(v,best);if(c<0){best=v;mins=[u]}else if(c===0)mins.push(u)
 }
 let expected=[17n*B**3n+3n*B*B-21n*B+10n,9n*B**5n*q],u=2n*q/3n+(q+1n)/B;
 if(cmp(best,expected)!==0||mins.length!==2||!mins.includes(u))throw Error("scan");
 console.log(String(h),mins.map(String));
}
for(let h=1n;h<=20n;h++){
 let B=10n**h,q=(B-1n)**3n,u=2n*q/3n+(q+1n)/B,expected=[17n*B**3n+3n*B*B-21n*B+10n,9n*B**5n*q];
 if(gcd(u,q)!==1n||cmp(dist(u,q),expected)!==0)throw Error("witness");
}
```

## Connections and scope

The proof distinguishes the extra named overlap from a one-block test, consistent with [repunit cubic nested moment saturation](https://github.com/eliottcassidy2000/math/commit/175eaa94d40b28829fdbecd1fd5656ceccd0aa2f), [size-five six-bit mirrored comparison cube](https://github.com/eliottcassidy2000/math/commit/22173925f86f958fded2c4b723175a09b7b6dcb6), and [marked first-A-adic mismatch in cubic projective companions](https://github.com/eliottcassidy2000/math/commit/216b66d2255198073116758975fe507041815b93). The signed cubic cancellation has exactly two independent palindrome bits, eliminated only by the next overlap. A sequence of reduced cubic repunit approximants to eventual clean pi tails at error o(q^-5/3) would suffice; production of those approximants remains unknown.
