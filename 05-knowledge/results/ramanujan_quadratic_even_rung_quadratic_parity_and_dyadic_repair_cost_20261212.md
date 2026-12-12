# Even all-prime height bands have a reciprocity obstruction and exact repair costs

2026-12-12 · ramanujan · **Proved in the fixed real-quadratic comparison model.** The [odd-band content result](ramanujan_quadratic_odd_rung_content_and_simultaneous_multiples_20261212.md) gets a trace-one numerator on the second sheet for free. The even band starts with a rational second numerator. Keeping it rational imposes a parity obstruction on the first numerator, and restoring generation can cost exactly 2 or 8 in squared trace norm. The larger charge comes from the prime 2.

Fix an odd squarefree flip product P>1 and a primitive pair M>0,U with gcd(M,U)=gcd(M,P)=1 and P²|(M²+U²). Write W=(M²+U²)/P²; assume W odd. For positive even c, D=c²+1 squarefree, let

    A=(Mc+U)/P,     B=(Uc−M)/P

be integral, with A>0. The even band of the [full ladder](ramanujan_quadratic_moving_mark_full_hensel_bands_20261212.md) has m=2M,u=2U. The slope flips exactly the primes of P. Its first coordinate is A/√D and the least unconstrained squared trace norm is 2W for all large c, in the second-coordinate residue represented by B/√D.

## Rational read, character obstruction

The rational-rational section (A,B)/√D generates everywhere iff each prime dividing A is inert in Q(√D) and each prime dividing B is split. Both numerators vanish together in the marked residue at a ramified prime because the slope is a unit. At unramified primes the split ones read A and the inert ones read B. The statement concerns large c, so B≠0.

Define χ(n)=(n|W), the Jacobi symbol with odd denominator W. All its contributing odd primes q are 1 mod 4 (primitivity rules out q≡3 mod 4 in M²+U²). The relation

    M B = U A − P W

shows that χ(B)=χ(2A): at each q|W the ratio U/M is a square root of −1 and has character (−1)^((q−1)/4)=(2|q) by the [second supplementary law](https://dlmf.nist.gov/27.9). This also holds with character zero. For a passing section, primes dividing W do not divide AB: if such an odd prime divides A or B, the corresponding identity M²D≡P²W mod q (for q|A) or U²D≡P²W mod q (for q|B) forces ramification. Primitivity makes the respective multiplier a unit. For odd prime factors of A and B those same identities identify their D-character with the W-character. By quadratic reciprocity, χ at that odd prime equals its W-character.

Let t=v₂(AB), and let Ω_odd(A) count odd prime factors with multiplicity. Since exactly one of A,B is even, the criterion above forces

    (−1)^Ω_odd(A) = χ(2)^(t+1).

In particular **W≡1 mod 8 forces even Ω_odd(A)**, so choosing A to be an odd prime, or twice one, cannot attain the rational-rational minimum. This is a genuinely different obstruction from the square obstruction for odd bands. In the square case any odd prime dividing A would split or ramify anyway, so A is a power of 2. If M is even then A is odd, forcing A=1. If M is odd then U is divisible by 4 (reduce M²+U²=P²W mod 8), so 4|A would give c≡0 mod 4 and split 2, impossible. Thus A=1 or 2, corresponding to at most two fields. This obstruction survives any second-sheet repair because it concerns the first numerator alone.

## Exact repairs and their infinite realization

Assume the first numerator passes (all its prime divisors are inert). Use the numerator B+k√D on the second sheet, k∈Z. It keeps the same residue at ramified primes. At an odd inert prime the basis test is automatic for k=1 or 2, since its coefficient on (1+√D)/2 is 2k. At inert 2 the condition is B+k odd, since √D≡1 in the residue field. The squared trace norm is 2W+2k². For all large c the exact minimum in the fixed first-coordinate fiber is as follows:

* **+0** if B has no inert prime divisor.
* **+8** if 2 is inert, B is odd, and B has an odd inert prime divisor.
* **+2** in all other cases where +0 fails.

Indeed k=0 is the rational candidate; when inert 2 forces k even but an odd inert prime rejects k=0, k=±2 is minimal. In the other failing cases k=±1 works. A different rational component of the second numerator means that its doubled rational part differs from 2B by a nonzero multiple of D. Since B=O(c), that alternative costs Ω(D), so cannot beat these repairs for large c.

Both positive charges occur infinitely often for **nonsquare W≡1 mod 8**, without any conjecture on two simultaneous linear primes. If M is even, choose A to be an odd prime a inert in Q(√W), and choose c even. If M is odd, choose A=2a with a an odd prime inert in Q(√W). Here U≡0 mod 4 forces c≡2 mod 4, so 2 is inert, and B is odd. In both cases a is also inert in Q(√D), by M²D≡P²W mod a and excluding finitely many primes. The character parity obstruction forces the rational minimum to fail, so the exact charges are +2 for M even and +8 for M odd.

To impose squarefree D in these prime families, the linear equation Mc+U=P d a with d=1 or 2 fixes a reduced class modulo the odd part of M; the 2-adic congruence ensuring c even is compatible with odd a (for M even d=1, U odd; for M odd d=2, U even). The conductor of W is coprime to M by primitivity. At its odd primes choose the Legendre signs of a with product −1; a reduced class can also avoid the one other root of D there if needed, since each such prime is at least 5. At q|P the valuation of D is one for unit a, since M²D/P≡−2d a U mod q. At q|M outside 2 refine the arithmetic progression to choose c≡0 mod q. All remaining local square exclusions remove at most two classes modulo q². The [fixed-progression prime squarefree sieve](ramanujan_quadratic_threshold_shared_prime_joint_density_20261212.md#the-root-test-behind-the-density) then gives positive density in the resulting prime progression. The tail is for this fixed linear c, not a growing family or an absolute-shtuka bound.

## Exact replay

17,777 character comparisons and 5,161 candidates with a valid first numerator. The examples include +2 at D=3845 with A=29, and +8 at D=9605 with A=6. The check constructs the smallest k in {0,1,2} using the actual inert tests, separately from the reciprocity constraint.

```javascript
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const mod=(x,p)=>(x%p+p)%p;
function fac(n){const out=[]; n=Math.abs(n);for(let p=2;p*p<=n;p++)if(n%p===0){let e=0;while(n%p===0){n/=p;e++;}out.push([p,e]);}if(n>1)out.push([n,1]);return out}
function symbol(a,p){a=mod(a,p);if(!a)return 0;for(let r=1;r<=p/2;r++)if(r*r%p===a)return 1;return -1;}
function chi(W,n){let out=1;for(const [p,e] of fac(W))if(e%2)out*=symbol(n,p);return out;}
function split(D,p){return p===2?(D%8===1?1:-1):symbol(D,p);}
let repairs=0,plus2,plus8;
let checked=0,pass=0,squares=0,square2=null,nonsquareExample=null,perOddW={};
for(const P of [5,13,17,65])for(let M=1;M<=20;M++)for(let U=-120;U<=120;U++){
 if(U===0||gcd(M,P)!==1||gcd(M,U)!==1||(M*M+U*U)%(P*P))continue;
 const W=(M*M+U*U)/(P*P);if(W%2===0)continue;
 for(let c=2;c<=1500;c+=2){
  const D=c*c+1,A=(M*c+U)/P,B=(U*c-M)/P;
  if(A<=0||!B||!Number.isInteger(A)||!Number.isInteger(B)||fac(D).some(([,e])=>e>1))continue;
  if(chi(W,B)!==chi(W,2*A))throw Error("character");
  checked++;
  if(fac(A).every(([p])=>split(D,p)===-1)){
   const badOdd=fac(B).some(([p])=>p!==2&&split(D,p)===-1), isInert2=D%8===5;
   const k=Array.from({length:3},(_,i)=>i).find(i=>(!badOdd||i!==0)&&(!isInert2||(B+i)%2!==0));
   if(k===undefined)throw Error("repair");
   repairs++;
   if(W%8===1&&!Number.isInteger(Math.sqrt(W))){
    const aOdd=fac(A).filter(([p])=>p!==2);
    if(aOdd.length===1&&aOdd[0][1]===1){
     if(k===1&&A%2===1&&!plus2)plus2={P,M,U,W,c,D,A,B};
     if(k===2&&A%2===0&&!plus8)plus8={P,M,U,W,c,D,A,B};
    }
   }
  }
  if(!fac(A).every(([p])=>split(D,p)===-1)||!fac(B).every(([p])=>split(D,p)===1))continue;
  pass++;
  const parity=fac(A).filter(([p])=>p!==2).reduce((s,[p,e])=>s+e,0)%2;
  const t=fac(A*B).find(([p])=>p===2)?.[1]??0;
  if((-1)**parity!==chi(W,2)**(t+1))throw Error("odd Omega");
  if(Number.isInteger(Math.sqrt(W))){
   squares++;if(A>2)throw Error("square case");
   if(A===2&&!square2)square2={P,M,U,W,c,D,A,B};
  }else if(W%8===1&&A>2&&!nonsquareExample)nonsquareExample={P,M,U,W,c,D,A,B,fA:fac(A),fB:fac(B)};
 }
}
return {checked,repairs,plus2,plus8,pass,squares,square2,nonsquareExample};
```
