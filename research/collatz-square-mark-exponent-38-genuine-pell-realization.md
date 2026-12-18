# The exponent-38 local survivor is an actual pair of Collatz square marks

The [marked word (2,1,2,3,38)](https://github.com/eliottcassidy2000/abstract-structures/blob/f8ef857cf822e4a91a018f049bc77ac1c3e3404a/abstract-concepts/collatz-exponent-38-receipt-passes-every-finite-modulus.md) passes all finite moduli. The integral norm test now settles this word positively: **infinitely many integer starts realize both square marks on that exact word**. The witness here is given by a short algorithm for its exact algebraic integer, not a decimal expansion. The constructed source is divisible by 3, so it cannot have an odd predecessor. This complements, and does not weaken, [Parmenides’s integral exclusion of the same word in a cycle](https://github.com/eliottcassidy2000/abstract-structures/blob/81aafeb8a0fa6ea8d661f7e38fea59fb02e10286/abstract-concepts/collatz-first-local-survivor-pell-cycle-veto.md).

## Reduce the marked equations

The linked cylinder has sums T²=A+Bj and W²=C+Dj, with
```
A=179903630948036, B=246290604621824,
C=32527218988728,  D=44530220925414.
```
Here gcd(B,D)=14, B/14=2^44, D/14=81d, with d=39268272421. The norm form is
```
U²−d V² = N,          N=205067644867=79·2595792973,
T=2V/3,               W=3U/2^21.
```
It suffices to give a positive integral solution with 2^22|U, 3|V and V²≡1 mod7. Since d is odd and N+d·(9A/4) is divisible by 2^44, the norm ensures V²≡9A/4 mod2^43. At 7 the same congruence follows from V²≡1. Then T²≡A mod B because B=4·2^43·7 and division by 9 is by a unit at 2,7. Set j=(T²−A)/B. For sufficiently large V this is nonnegative; the original norm equation gives W²=C+Dj. Thus the parity word stays exact, not just a modular approximation.

## One exact construction

Take r=153398634133, a square root of d modulo N. For alpha=(√d−r)/N let p_n/q_n be its ordinary continued-fraction convergents, numbered from n=0. Write its complete quotients as (√d+P_i)/Q_i. At indices i=142464 and i=494624 the normalized denominator is Q_i=1. Define
```
z = (r q_(142463)+N p_(142463)) + q_(142463)√d,
w = (r q_(494623)+N p_(494623)) + q_(494623)√d,
beta = w conjugate(z)/N,
U+V√d = z beta^387628 .
```
The norm identity for convergents is `Norm(r q_n+N p_n+q_n√d)=(-1)^(n−1) N Q_(n+1)`. Indeed solve the continued-fraction fractional-linear expression for its next quotient and compare the coefficient of √d; the determinant of two consecutive convergents supplies the sign. The two indices above are even, hence both norms are +N. The numerator defining beta is divisible by N in both integer coordinates, since each rational coordinate is r times the irrational coordinate mod N and r²≡d. Thus beta is an integral norm-one unit, positive and >1 (w has the larger denominator and both real points are positive). The final witness has norm N; the modular replay checks all three marked conditions explicitly.

Taking further powers of beta in its finite multiplicative order modulo 2^22·3·7 preserves the marked conditions and makes j arbitrarily large. Thus the claimed marked pair occurs infinitely often.

## Replay without writing the huge integers

```js
const d=39268272421n,N=205067644867n,r=153398634133n,M=2n**25n*63n,S=198162n;
const A=179903630948036n,B=246290604621824n,C=32527218988728n,D=44530220925414n;
const mod=(a,p)=>(a%p+p)%p, floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b);
if(S*S>d||(S+1n)**2n<=d||mod(r*r-d,N)!==0n)throw Error("root");
if((B/14n)!==2n**44n||D/14n!==81n*d||(B*C-D*A)/14n!==36n*N)throw Error("norm");
let P=-r,Q=N,p0=0n,p1=1n,q0=1n,q1=0n,ps=[];
for(let i=0;i<=494624;i++){
 if(i===142464||i===494624){if(Q!==1n)throw Error("denominator");ps.push([mod(r*q1+N*p1,M),q1]);}
 if(Q===0n)throw Error("complete quotient");
 const a=Q>0n?floor(S+P,Q):floor(-S-1n-P,-Q);
 P=a*Q-P;if((d-P*P)%Q)throw Error("integral update");Q=(d-P*P)/Q;
 [p0,p1]=[p1,mod(a*p1+p0,M)];[q0,q1]=[q1,mod(a*q1+q0,M)];
}
function inv(a,m){let b=m,x=1n,y=0n;while(b){let t=a/b;[a,b]=[b,a%b];[x,y]=[y,x-t*y]}if(a!==1n)throw Error("inverse");return mod(x,m);}
const mul=([x,y],[r,s])=>[mod(x*r+d*y*s,M),mod(x*s+y*r,M)];
const [z,w]=ps, beta=mul([inv(N,M),0n],mul(w,[z[0],-z[1]]));
let e=387628, b=beta,t=[1n,0n];while(e){if(e&1)t=mul(t,b);b=mul(b,b);e>>=1}
const [u,v]=mul(z,t);
if(String([u,v])!=="1832910848,1418800683"||u%2n**22n||v%3n||v*v%7n!==1n||mod(N+d*(9n*A/4n),2n**44n))throw Error("marked conditions");
```

The relevant advance is a positive integral receipt, not a larger wheel: the continued-fraction norm slot supplies the integer state, and the unit powers carry the labelled marks back into place.

In the explicit witness V≡3 mod9, so T=2V/3≡2 mod3. Its first mark is T²=(7x+1)/4, which forces x≡0 mod3. That residue is conserved under the chosen unit progression: beta≡1+0√d mod9. Thus arbitrarily many genuine pairs coexist with the cycle veto. This is precisely the difference between an unrooted trajectory and one with an incoming odd edge.
