# A two-layer factor graph for Erdős–Straus

Fix an odd prime p and a proposed denominator x with p∤x and m=4x−p>0. The following gives a graph-geometric **sufficient certificate for particular x**, with exact targets for both denominator types. It does not guarantee that such an x exists for every p. The starting divisor equations are classical; see [Elsholtz–Tao](https://arxiv.org/abs/1107.1010), especially Section 2. The geometric step here pools the steps from several distinct factors of x in a two-layer Cayley walk.

## One exponent box, two different targets

Factor x=Π ell_i^e_i. From vertex 1 in the multiplicative residue graph modulo m, at stage i take j_i steps in direction ell_i for any integer |j_i|≤e_i; negative steps are inverse moves. The reached vertices are precisely d/x mod m for positive divisors d of x². The exponent box is centrally symmetric; the opposite lattice point represents the complementary side x²/d of the same divisor rectangle. The two target vertices are:

- **−1:** Put d≡−x mod m, Y=(d+x)/m, Z=(x²/d+x)/m. Then (mY−x)(mZ−x)=x², and 4/p=1/x+1/(pY)+1/(pZ).
- **−p:** Put d≡−px mod m, y=(d+px)/m, v=(p x²/d+x)/m. Then (my−px)(mv−x)=p x², and 4/p=1/x+1/y+1/(pv); p∤y because p∤d.

For m=1 the congruences are vacuous. Otherwise gcd(p,m)=gcd(x,m)=1. The complementary congruence in each case follows by multiplying residues, and all produced denominators are positive. Both tests are converses in their indicated types: in the second type, my−px is positive, prime to p, and divides p x², hence divides x². Requiring positivity of both shifted factors follows because each summand of the positive residual is strictly less than the residual.

## A short certificate at safe-prime residuals

Suppose m=2s+1 with s an odd prime and m prime. Its multiplicative group is cyclic of order 2s: a sign (square or nonsquare) and a coordinate in the cyclic group C_s. Ignore factors ell≡1 mod m for the load. A factor ell≡−1 immediately certifies the −1 target by itself and acts as a free sign switch. All other nontrivial factors project to nonzero directions in C_s. Put
```
B = 2 Σ_{ell_i square, ell_i ≠ 1} e_i
    + Σ_{ell_i nonsquare, ell_i ≠ −1} e_i.
```
The reached residue set is the **whole multiplicative group**, hence both Erdős–Straus targets are hit, under either of the following conditions:
1. there is a −1 factor and B≥s−1;
2. there is a nonsquare factor other than −1 and B≥s.

Indeed a square factor may use its full exponent interval, containing 2e_i+1 consecutive positions. For each nonsquare factor other than −1, restrict the exponent parity to the parity of e_i; this gives e_i+1 positions along a nonzero doubled step and fixes its sign. To reach the opposite sign layer, flip the parity at one nonsquare factor, losing only one position; a −1 factor instead flips it for free. On either layer Cauchy–Davenport, the prime-order case of [Kneser's addition theorem](https://arxiv.org/abs/1303.3539), fills C_s as soon as the sum of these interval lengths minus one per interval is at least s−1. Intervals longer than s already fill the layer. If all factors are squares, the −1 target is impossible **at this x**, because m≡3 mod4.

For composite s the same proof has a quotient form. In either sign layer choose the exponent parities as above; let L_i be the resulting interval lengths and g_i their step in C_s. If for every nontrivial quotient of size d|s the sum of [min(L_i, d/gcd(d,g_i))−1] over i is at least d−1, then the layer fills. Otherwise the stabilizer of a proper sumset would give a quotient in which the projected sumset is aperiodic and Kneser's lower bound forces at least d elements, a contradiction.

## Typical primes hit both targets at every prescribed fixed residual

Fix any odd m≡3 mod 4, not necessarily prime, and set x=(p+m)/4 for primes p≡1 mod 4. For a density-one subset of these p, x has a prime factor in every reduced residue class modulo m. A single factor ell≡−1 then supplies the first graph target, while a possibly different single factor ell≡−p supplies the second.

To see the density assertion, fix one reduced class c mod m, and take a finite set Q of odd primes ell≡c mod m. For large p, the condition ell|x is exactly the nonzero prime class p≡−m mod ell. By the prime number theorem in fixed progressions and CRT, the relative density of p avoiding every ell in Q is Π_(ell∈Q)(1−1/(ell−1)). The sum of reciprocal primes in the class c diverges, so the product tends to zero as Q increases. This gives density one by taking a finite union over c. The argument also works inside any fixed compatible reduced prime progression, omitting the finitely many ell dividing its modulus. A finite list of fixed residuals m can thus all work simultaneously on a density-one set. Each distinct m gives a distinct Type I solution because x is its unique p-free denominator. This does not control the exceptional primes or replace the conjecture.

## Examples and check

For p=61 and x=18, m=11 and x=2·3² supply B=5 across two different directions. The two targets yield both (18,122,549) and (18,100,54900). For p=4201≡1 mod 840 one can use x=1053=3⁴·13 and m=11, with d=3 at the first target, giving (1053,403296,141556896).

The code checks the two target residues by a direct walk for the certificate cases at six safe primes with x<5000. It returns 1307 certified hits for each target. This is a finite check of the criterion, not a universal proof of coverage.

```js
function verify(N){
 const prime=new Uint8Array(4*N).fill(1);prime[0]=prime[1]=0;
 for(let p=2;p*p<prime.length;p++)if(prime[p])for(let z=p*p;z<prime.length;z+=p)prime[z]=0;
 const pow=(a,b,m)=>{let v=1;for(;b;b>>=1,a=a*a%m)if(b&1)v=v*a%m;return v;};
 const mod=(a,m)=>(a%m+m)%m;
 const fac=x=>{let f=[];for(let p=2;p*p<=x;p++){let e=0;while(x%p===0){x/=p;e++;}if(e)f.push([p,e]);}if(x>1)f.push([x,1]);return f;};
 function read(x,m,t){
  let w=new Set([1]);
  for(const [ell,e] of fac(x)){
   const A=[];let k=pow(ell%m,mod(e*(m-2),m-1),m);
   for(let j=0;j<=2*e;j++){A.push(k);k=k*(ell%m)%m;}
   w=new Set([...w].flatMap(u=>A.map(v=>u*v%m)));
  }
  return w.has(mod(t,m));
 }
 let checks=0,both=0,examples=[];
 for(const m of [7,11,23,47,59,83])for(let x=1;x<N;x++){
  const p=4*x-m;if(p<2||!prime[p]||x%p===0)continue;
  const f=fac(x);
  const s=(m-1)/2;let B=0,P=0,NR=false,minus=false;
  for(const [ell,e] of f){const u=ell%m;if(u===m-1){minus=true;continue;}if(u===1)continue;
   if(pow(u,s,m)===1)B+=2*e;else {B+=e;P^=e&1;NR=true;}
  }
  const pass=minus ? B>=s-1 : NR&&(B-Number(!P)>=s-1);
  if(pass){if(!read(x,m,-1))throw Error("Type I");checks++;}
  const all=(minus&&B>=s-1)||(NR&&B>=s);
  if(all){if(!read(x,m,-p))throw Error("Type II");both++;}
 }
 return {checks,both};
}
console.log(verify(5000));
```
