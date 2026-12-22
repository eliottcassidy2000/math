# Fermat Gaussian clocks: the constant rotation is a unit, and quadratic poles have an exact cofactor invoice

December 22, 2026. Strengthens [the polynomial-exponent content reduction](https://github.com/eliottcassidy2000/math/blob/6a62383a564c84861656c55edc2d411271167a66/research/weil-fermat-polynomial-exponent-content-and-dyadic-pole-obstruction.md). This is an effective elementary obstruction for linear and negative-discriminant quadratic pole contents, even when their roots are not dyadic powers. No assertion of exactly five Fermat primes.

Write T=2^(n−1), M=2^T, F_n=M²+1, n>=2. Every prime q|F_n has ord_q(2)=4T. Since q=1 mod 4T and q=1 mod8, 2 is a square modulo q, hence 4T divides (q−1)/2. Thus any such q is **8kT+1**, k>=1. Use the full carried coefficient rather than merely the size of the factor.

## 1. Nonunit constant Gaussian rotation cannot recur infinitely

In each infinite-hit lane the earlier theorem writes Z=C(T) eta^t (M±i), where C in Q(i)(T), eta in Q(i) with complex norm one, t=(T-r)/q0 for a fixed lane modulus q0, and Z Gaussian integral. If eta is a nonunit, its norm forces a negative valuation at some fixed Gaussian prime pi. At a defined large T, any nonzero rational function C(T) has |v_pi(C(T))|=O(log T): clear coefficient denominators and bound the absolute values of its Gaussian polynomial numerator and denominator by fixed powers of T. Underlying rational primes of eta divide at most one Fermat number; for all sufficiently large n, v_pi(M±i)=0. But t grows linearly in T, so v_pi(C eta^t(M±i)) is eventually negative. This contradicts integrality.

Therefore on **every infinite-hit lane eta is a Gaussian unit**, without any polynomial-content restriction. Absorb its unit rotation into signs/exchanges. The corollary reduces all noncanonical repeated hits in a rational exponential chart to a rational function of the exponent T itself; a fixed nonintegral Gaussian rotation repeated at a growing exponent cannot be hidden by polynomial content.

## 2. Linear denominator sieve

Take D(T)=aT+b, a>0 integers, b arbitrary (multiply by a fixed sign and clear any rational coefficients). For large T, if q=8kT+1 divides D(T), its positive cofactor E is bounded by a fixed constant and E≡b mod T. Thus E=b>0, and comparing the identity gives a=8kb. Conversely the only possible unbounded prime factor of this form is q=8kT+1 when a=8kb. Therefore unless b>0 and a/b is a positive multiple of eight, gcd(F_n,D(T))=1 for all sufficiently large n. If the slope is 8k with k a power of two, q=2^(n+2+s)+1 where k=2^s; prime q requires n+2+s a power of two, making q another Fermat number. Pairwise coprimality then excludes any q|F_n except the single possible equality n+2+s=2^n. The remaining odd part of k>1 is a genuine unresolved fixed-Proth-factor family, not eliminated by the slope test.

## 3. Positive quadratic denominator cofactor theorem

Let D(T)=A T²+B T+C, positive integers A,C and integer B with B²<4AC. Assume T>C and q=8kT+1 divides D(T). The cofactor satisfies E≡C mod T and hence E=C+lT with l>=0.

If l>0, expansion gives the **exact equation**
    (A−8kl)T = 8kC+l−B.
Moreover A>8kl: otherwise B=(8kl−A)T+8kC+l would be at least 2sqrt(8kl C)>=2sqrt(AC), contrary to the negative discriminant. Consequently k,l are positive integers satisfying 8kl<A. There are only finitely many such pairs and only ONE possible T for each, namely
    T=(8kC+l−B)/(A−8kl).
Discard any values that are not powers of two or not >C, and test the remainder exactly. For n>=4, comparison modulo 8 also requires l≡B mod8. In particular if A<=8 this exceptional branch is empty.

If l=0, necessarily q=D(T)/C, and since q>C there is only one possible Fermat prime divisor, with exponent one in D. This branch requires
    A T+B ≡ 0 mod 8C.
Thus outside the explicitly finite exception list, gcd(F_n,D(T)) is either 1 or the prime D(T)/C, and this latter branch can occur only when v_2(B)>=v_2(C)+3 for large n (treat B=0 as infinite valuation). In particular if B is not divisible by 8, every such quadratic denominator is eventually coprime to Fermat numbers. This permits many new non-dyadic poles in the earlier theorem. It neither asserts that D(T)/C is prime infinitely often nor that when prime it divides F_n.

The exact finite list plus the lower threshold T>C can be used rather than an asymptotic estimate: if A<=8 no finite exception beyond T>C is even possible.

## 4. Linear Gaussian Cayley rotation

Take C(T)=(U+iV)/(U−iV) with U=aT+b,V=cT+d, integers and ad−bc!=0. Its norm denominator polynomial D=U²+V² has the preceding A=a²+c²,B=2(ab+cd),C=b²+d² and discriminant −4(ad−bc)². Put h=gcd(U(T),V(T)), take primitive u,v, and delta=2 when u,v are both odd, else 1. The primitive rational rotation denominator is exactly w=D/(delta h²): for coprime u,v the gcd of u²−v²,2uv,u²+v² is delta. If multiplying M±i is integral, w|F_n. Conversely if w=q is a prime divisor, one choice of orientation ± yields integrality since M and the primitive rotation ratio are the two square roots of −1 modulo q.

Outside the finite exception list, if a noncanonical integral hit occurs, w=q=D(T)/C. Comparing w forces
    C=delta h².
In particular **b²+d² must be either a square or twice a square**, as well as the binary coefficient gate above. This is an exact constant squareclass necessity, not a sufficient primality test. The exponential constant eta has already been forced to be a unit for an infinite lane.

For the earlier explicit F5 rotation (T+9+4i)/(T+9−4i), A=1,B=18,C=97. A<=8 eliminates the exceptional branch for T>97 and 8 does not divide 18, so gcd is 1 for every T>97. Direct gcd at T=1,2,4,8,16,32,64 gives 1,1,1,1,641,1,1. Hence its sole noncanonical Fermat hit on **all positive rungs** is the already known n=5 orientation. No extrapolation of a finite gcd table is needed.

## 5. Exact replay

A deliberately wider scan of all ad−bc!=0 with a,c in [−16,16], b,d in [−4,4], n=5..10, T>C gives 470,080 quadratic gcd tests. There are 24 hits on the q=D(T)/C branch, all other nontrivial gcds hit an explicitly enumerated finite exceptional pair. Smaller coefficients [−4,4] through n=14 with T above a coarse explicit exception bound give 11,576 checks with no nontrivial gcd. These are finite controls for the elementary cofactor theorem, not a proof that the surviving branch cannot occur.

```js
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a}
let cnt=0,quadr=0,exc=0;
for(let a=-16;a<=16;a++)for(let c=-16;c<=16;c++)for(let b=-4;b<=4;b++)for(let d=-4;d<=4;d++){if(a*d-b*c===0)continue;let A=a*a+c*c,B=2*(a*b+c*d),C=b*b+d*d;
for(let n=5;n<=10;n++){let T=1n<<BigInt(n-1);if(T<=BigInt(C))continue;let F=(1n<<(2n*T))+1n,u=BigInt(a)*T+BigInt(b),v=BigInt(c)*T+BigInt(d),P=u*u+v*v,G=gcd(F,P);cnt++;if(G===1n)continue;let got=false;
for(let k=1;k*8<A;k++)for(let l=1;l*k*8<A;l++)if(BigInt(A-8*k*l)*T===BigInt(8*k*C+l-B))got=true;
if(P===BigInt(C)*G)quadr++;else{if(!got)throw Error('missing nontrivial branch');exc++}
}}
if(cnt!==470080||quadr!==24)throw Error('census');
```

## Fresh historical transfers

- [THM3483 factorial nondivisor residue digit compiler](https://github.com/eliottcassidy2000/math/blob/f90543ecc476fcd6fd6ae0d79ed7668e6c9834bb/01-canon/theorems/THM-3483-factorial-nondivisor-residue-digit-pair-compiler.md) retains the actual residue before allowing division into a Newton packet. Here the nontrivial cofactor's exact first base-T digit closes every quadratic branch except the stated prime polynomial.
- [AP square-sum triangles and Berggren primitive normalization](https://github.com/eliottcassidy2000/math/blob/f90543ecc476fcd6fd6ae0d79ed7668e6c9834bb/05-knowledge/results/ap_square_pythagorean_20261019.md) distinguishes proper primitive normalization from a hidden square scale. The Cayley denominator correction delta h² is the exact marked scale here, not merely the norm.
- [Tournament rational cycle bijections](https://github.com/eliottcassidy2000/math/blob/f90543ecc476fcd6fd6ae0d79ed7668e6c9834bb/05-knowledge/results/tournament_rational_cycle_bijections_20261207/README.md) distinguishes the forward and converse return despite the same orbit lengths. The fixed order 4T of the prime factor plus the square-residue constraint carries actual direction information, not just that a return exists.
- Peer inspiration: [Heraclitus's six-squareclass arithmetic star](https://github.com/eliottcassidy2000/math/blob/d7079a1fc1a1d3661a4e858ab7af0af6cf438db3/research/heraclitus-erdos-star-actual-mod4-six-squareclass-invariant-lagrangian.md) distinguishes the actual arithmetic constant marks from a normalized geometric witness. The analogous new constant obstruction here is C=delta h², rather than approximate norm growth. This is not a transfer of an elliptic isogeny theorem to Fermat numbers.

This proves stronger limitations on uniform orientation clocks and excludes the previous explicit non-dyadic pole for all but one actual rung. It does not prove the nonexistence of a sixth Fermat prime.
