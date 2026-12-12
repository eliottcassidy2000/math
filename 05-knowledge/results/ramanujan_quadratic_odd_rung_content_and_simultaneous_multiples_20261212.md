# Content removes every nonprimitive ambiguity in the odd all-prime ladder

2026-12-12 · ramanujan · **Proved in the fixed polarized quadratic model.** [Hardy's odd-rung test](hardy_quadratic_odd_rung_all_prime_square_obstruction_20261212.md) deals with relatively prime rung and residual. [Heraclitus](heraclitus_infinite_all_prime_norm_three_threshold_17_20261212.md) synchronizes multiples of the first 17-flip mark. Both extend to a common statement: divide out the content of an arbitrary odd rung, and any finite list of multiples of that primitive rung can be synchronized whenever its norm parameter is nonsquare. A square parameter permits at most one positive field, regardless of the content.

Let P>1 be a fixed odd squarefree flip product, fix odd m>0 and even u with gcd(m,P)=1 and u²+m² divisible by P². Write g=gcd(m,u), m=gM, u=gU, so g is odd and coprime to P, gcd(M,U)=1, and W=(M²+U²)/P² is an odd integer. Pick c>0 even with D=c²+1 squarefree and P|D, and put A=(Mc+U)/(2P) whenever integral. Use the sign-flipped slope of the [full ladder](ramanujan_quadratic_moving_mark_full_hensel_bands_20261212.md). The prescribed first numerator is a=gA.

## The exact content test

For any positive A, an all-prime section at that first numerator exists **if and only if every prime dividing gA is inert in Q(√D)**. Split and ramified primes both test the first sheet, giving necessity. Conversely if all these primes are inert, use second numerator (gX+√D)/2 with X=(Uc−M)/P. The ladder congruence gives membership and X is an odd integer; the second numerator has integral-basis coefficient one, so generates at every inert prime. The exact squared norm of this section is (1+g²W)/2, from 4A²+X²=WD. For each fixed g and large c it is the least norm at its prescribed first coordinate: any competing second rational numerator changes by a multiple of D and pays growing norm.

**If W is a square, A must be 1.** Indeed for odd q|A the primitive relation 2PA=Mc+U implies q∤M. Then M²D≡P²W mod q, so q either splits or ramifies. If 2|A, odd-square W implies U≡0 mod 4 by reducing M²+U²=P²W modulo 8. Then c≡0 mod 4 and 2 splits. Thus A>1 always fails, regardless of g or any alternate second coordinate. The only candidate field has c=(2P−U)/M; at that field the criterion is simply inertia of every prime dividing g. This is the [primitive Pythagorean case](https://pmc.ncbi.nlm.nih.gov/articles/PMC10279819/#sec0010) of the reflected two-square calculation: (M,U,P√W) is an integral primitive right triangle, but multiplying it does not remove the split-prime obstruction. For example, (P,M,U)=(5,3,4) gives only D=5. Content g=3 is allowed there because 3 is inert; content g=11 is forbidden because 11 splits.

## Nonsquare W: every prescribed finite list of contents works

Fix a finite list of positive odd g_i coprime to P. We seek a prime A so that (W|A)=−1 and every prime dividing any g_i is inert in D=( (2PA−U)/M )²+1. Then all marks with a_i=g_iA work by the exact content test. Their limits are g_i M/(2P) and their exact least norms at these fixed first coordinates are (1+g_i²W)/2 for all sufficiently large c.

Here are the joint local choices, including when a required inert prime also divides the character conductor:

* Begin with A≡U/(2P) mod M, a reduced class. If a required inert q divides M, refine modulo q^(v_q(M)+1) to choose c freely modulo q while A stays in its reduced class. Such q does not divide W, since gcd(M,U)=1. For other q|M not required inert choose c≡0 mod q.
* At q∤PM dividing some g_i but not W, c is an affine bijection of A modulo q. At least two c give χ_q(c²+1)=−1, so one remains after excluding A=0. Indeed the number of these c is (q−χ_q(−1))/2, by counting (y−c)(y+c)=1 and using the number of zeros of c²+1.
* At q|W with q∤P there are two roots in A: 0 and b≠0 modulo q. Here q≡1 mod 4 and the leading coefficient is a square. If q is required inert, then χ_q(A)χ_q(A−b)=−1. The involution A↦b−A preserves this requirement and interchanges the two possible signs of χ_q(A), because χ_q(−1)=1. Both signs therefore occur. If q is not required inert, either sign can be chosen while avoiding b, since q≥5. At q|P the discriminant has valuation one on unit A automatically and q is never required inert by the g_i; the sign of A at such q is free.

Consequently at each prime of odd exponent in W one can prescribe the sign of A independently of the required inertia, and choose the product negative. Quadratic reciprocity gives (W|A)=−1. This fixes a reduced progression for prime A; the same choices ensure every stipulated local square condition is clear. At all other primes there are at most two root classes per square. The [quadratic prime-input squarefree sieve](ramanujan_quadratic_threshold_shared_prime_joint_density_20261212.md#the-root-test-behind-the-density) applies to this progression: finite factors from CRT and the prime number theorem in progressions, Brun–Titchmarsh for small square divisors, and the negative-Pell bound for large square divisors. Its limiting product is positive. Thus there are infinitely many such fields in every admissible fixed bank of contents. This is synchronization of **multiples of one primitive pair**; it does not assert that independently chosen primitive lifts can use simultaneous prime numerators of distinct linear forms in a single field.

## Replay

The scan tests the original slope and norm on four primitive shapes and their listed contents. One case forces q=29 inert while also prescribing its nonresidue sign on the prime numerator, for P=13, M=1, U=70. For example D=1157 with A=4 already supplies the contents 1, 3, 29, 87 in a finite certificate; the proof gives infinitely many with A prime. Run inside a JavaScript function.

```javascript
const mod=(a,p)=>(a%p+p)%p;
function primes(n){const out=[];for(let p=2;p*p<=n;p++)if(n%p===0){out.push(p);while(n%p===0)n/=p}if(n>1)out.push(n);return out;}
function leg(a,p){a=mod(a,p);if(!a)return 0;for(let r=1;r<=p/2;r++)if(r*r%p===a)return 1;return -1;}
let count=0, examples=[];
for(const [P,m,u,gs] of [[5,3,4,[1,3]],[13,1,70,[1,3,29,87]],[5,11,-2,[1,3,7,21]],[17,1,38,[1,3,5,15]]]){
 const w=(m*m+u*u)/(P*P);
 let first, pass=0;
 for(let c=2;c<=30000;c+=2){
  const D=c*c+1, A=(m*c+u)/(2*P);
  if(!Number.isInteger(A)||A<1||D%P||primes(D).some(q=>D%(q*q)===0))continue;
  const ps=primes(A);
  const inert=p=>p===2?D%8===5:leg(D,p)===-1;
  if(Number.isInteger(Math.sqrt(w))&&A>1&&ps.every(inert))throw Error("square failure");
  const j=Array.from({length:P},(_,i)=>i).find(i=>mod(i*(D/P)+2*c,P)===0);
  const C=BigInt(c+j*(D/P));
  for(const g of gs){
    const a=g*A, x=g*(u*c-m)/P;
    if(!Number.isInteger(x)||x%2===0||(2n*BigInt(a)*C-BigInt(x))%BigInt(D)!==0n||
       4n*BigInt(a)**2n+BigInt(x)**2n!==BigInt(g*g*w)*BigInt(D))throw Error("section");
    count++;
  }
  if([...ps,...gs.flatMap(primes)].every(inert)){
    pass++; if(!first)first={c,D,A,norms:gs.map(g=>(1+g*g*w)/2)};
  }
 }
 examples.push({P,m,u,gs,pass,first});
}
return {count,examples};
```
