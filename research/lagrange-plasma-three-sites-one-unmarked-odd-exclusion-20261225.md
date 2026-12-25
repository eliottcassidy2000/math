# Unbalanced three-site clocks: one unmarked odd, and a long-base two-unmarked case

This extends the [all-marked three-site result](https://github.com/eliottcassidy2000/each-problem/commit/7c90b32f42a1c0b8674fd0af3dfa4277de47efed) and is independent of the balance hypothesis in [Hardy's sparse physical-bank result](https://github.com/eliottcassidy2000/math/commit/c29573ec0dbc4b6ed1aebd3f3ed9eebe5df4f89e). Use the [cyclotomic resultant tariff](https://github.com/eliottcassidy2000/math/commit/b3464d9023e33ac7ab61d2c848075cb42410514a).

**Result.** At a divisibility-maximal period \(t\) with exactly three disjoint adjacent swaps, the primitive bank cannot cancel in full on any base word with exactly \(H=4\) odd departures. This holds for every base length, every period and all phases. The same holds for \(H=5\) when \(L\ge14\). Other maximal clocks are unrestricted, and no balance hypothesis is used.

Let \(X=2^L>Y=3^H\); normalize by the common signed monomial of the three marks. Write their positions in increasing order. The first coefficient has magnitude at most \(3^{H-1}\) (all preceding twos stripped); the third is at most \(X/4\). If \(d\) unmarked odd departures occur between the second and third sites then their first positions are separated by at least \(2+d\), while their suffix odd counts differ by \(1+d\). Thus the middle coefficient is at most \((X/4)3^{1+d}2^{-2-d}\).

**One unmarked odd \(H=4\).** Here \(d\le1\); the total coefficient sum \(C\) is at most \(27+17X/32\). This is at most \(2(X-81)/3\) once \(L\ge10\). The primitive bank has size
\[
 P_t=\Phi_t(X,Y)/\kappa,\quad \kappa=1\text{ or its one nonprimitive prime }p\ge5.
\]
The root bound \(\Phi_t(X,Y)\ge\max(X-Y,\sqrt{XY})^{\varphi(t)}\) and \((3/2)^{p-1}>p\) give \(P_t>C^{\varphi(t)}\) at \(L\ge10\). Therefore the nonzero phase resultant, bounded by \(C^{\varphi(t)}\), cannot take the whole bank.

For \(L=7,8,9\) the respective integer majorants for \(C\) are \(95,163,299\); lower root bounds \(B\) are \(101,175,431\). If \(\kappa=1\) the argument is complete. Every \(B/C\ge101/95\), and \((101/95)^{p-1}>p\) for \(p\ge101\), by testing 101 and increasing the quotient of the two sides thereafter. For \(5\le p<101\) only \(t=\operatorname{ord}_p(X/Y)p^e\), \(e\ge1\), can have nonprimitive factor \(p\) (the standard cyclotomic/LTE criterion). Test \(B^{\varphi(t)}>p C^{\varphi(t)}\); once true for one \(e\), it stays true. Exactly eleven fail this simplified bound, but all eleven pass \(\Phi_t(X,Y)>p C^{\varphi(t)}\) by exact arithmetic:
\[
 (L,t)=
 (7,20),(7,21),(7,22),(7,52),(7,38),(7,47),
 (8,5),(8,25),(8,7),(8,39),(8,68).
\]
No phase enumeration is necessary.

**Two unmarked odds \(H=5\), \(L\ge14\).** Here the magnitudes \(c_1,c_2,c_3\) are bounded by \(81,27X/64,X/4\). Thus \((X-Y)/C>29/20\) in this length range (check at \(X=16384\); the ratio increases). The \(1\)-norm resultant test works for \(\kappa=1\), for \(\kappa=p\ge7\) using \((29/20)^{p-1}>p\), and for \(\kappa=5,\varphi(t)\ge8\). Only \(t=5,10\) can remain.

In either case regard the primitive-root values up to signs as the four nontrivial fifth-root values; for \(t=10\) use the half-period relation and oddness of the primitive exponents. If the phases of the last two sites differ in this effective five-cycle, the mean-square norm of their two terms is at most \(c_2^2+c_3^2+c_2c_3/2\), since the average cross character is \(-1/4\) before its possible sign. Adding the first term by the triangle inequality in mean square bounds the root-mean-square norm by \(81+(11/20)X<(14/25)X\). On the other hand \(P_t^{1/4}\ge(X-Y)/5^{1/4}>(13/20)X\). The Ramanujan-energy resultant test therefore passes. If the two phases coincide up to sign, group them and rotate the at most two resulting phases into a five-cycle interval of width at most two. The nonzero phase numerator (distinct swap valuations ensure nonvanishing even after grouping) has magnitude at most \(CX^2\), which is smaller than \((X-Y)^4/5\le P_t\). This also passes.

Here is the finite arithmetic core for the \(H=4\) comparisons, using the explicit order criterion rather than a cutoff in \(t\):

~~~js
const checked=[];
const pow=(x,n)=>BigInt(x)**BigInt(n);
function phiHom(X,Y,t,memo){
  if(memo.has(t)) return memo.get(t);
  let z=pow(X,t)-pow(Y,t);
  for(let d=1;d<t;d++) if(t%d===0) z/=phiHom(X,Y,d,memo);
  memo.set(t,z); return z;
}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
if(pow(101,100)<=101n*pow(95,100)) throw Error('tail');
for(const [L,C,B] of [[7,95,101],[8,163,175],[9,299,431]]){
  const X=2**L,Y=81,memo=new Map();
  for(let p=5;p<101;p++){
    let isPrime=true;
    for(let j=2;j*j<=p;j++) if(p%j===0) isPrime=false;
    if(!isPrime)continue;
    let d=0,x=1,y=1;
    do { d++; x=x*(X%p)%p; y=y*(Y%p)%p; } while(x!==y);
    let phid=0;
    for(let j=1;j<=d;j++) if(gcd(j,d)===1) phid++;
    for(let t=d*p,ph=(p-1)*phid;pow(B,ph)<=BigInt(p)*pow(C,ph);t*=p,ph*=p){
      if(phiHom(X,Y,t,memo)<=BigInt(p)*pow(C,ph)) throw Error([L,t]);
      checked.push([L,t]);
    }
  }
}
if(checked.length!==11) throw Error(JSON.stringify(checked));
~~~

For \(H=5,\ L<14\) and for general larger weight this note makes no universal claim. All exclusions are for the marked periodic-exchange grammar, not arbitrary positive cycles or divergent orbits.
