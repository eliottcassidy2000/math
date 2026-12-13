# Erdős–Straus as a signed ladder in the divisor lattice

**Exact geometric criterion, not a proof of the conjecture.** [Erdős #242](https://grandchallenge.ai/MATH-PROGRAMME/erdos/problems/0242/) asks for 4/n as a sum of three positive unit fractions for every n≥2. It is enough to work with primes. We use the two standard types in [Elsholtz–Tao, §2](https://arxiv.org/pdf/1107.1010#page=11): precisely one or precisely two denominators are multiples of the prime p. Their usual polynomial coordinates parametrize solutions. The new read here keeps a different mark: the same physical divisor cloud tests both types on one prism or antipodal ladder.

Fix an odd prime p and an integer x with p/4 < x ≤ 3p/4. Write e=4x−p. At e=1 the Type II row works immediately. Otherwise let G be the units modulo e and S the residues of all positive divisors of x. Put a=−p mod e and b=−1 mod e. Use a Cayley graph on G with undirected edges of step a and step b, allowing a loop when a=1. Then:
- There is a Type I solution containing x iff two divisor residues have ratio a (an a-edge in S, including loops).
- There is a Type II solution containing x iff two divisor residues have ratio b (a b-edge in S).

In particular a counterexample prime would require S to be independent in **every** row. Conversely, finding one edge constructs an explicit witness. This is an exact reformulation for primes: the smallest denominator of any solution is at most 3p/4 and greater than p/4. For odd p one or two denominators, not zero or three, must be divisible by p, as is seen modulo p and from the impossibility of three reciprocals each at most 1/p.

## Forward and inverse

A pair of divisors u,v of x gives d=xu/v dividing x², with partner d'=xv/u. Conversely every factorization dd'=x² has this form: split the positive and negative parts of v_l(d)−v_l(x), for each prime l|x. The ratio u/v is the normalized edge mark. It is stronger than counting how many divisors x has.

If the edge is Type I, d≡−px (mod e). The inverse sends it to
```
(x, (d+px)/e, (p²d'+px)/e).
```
This follows from the hyperbola (ey−px)(ez−px)=(px)²: the factor for the non-p denominator is prime to p, hence divides x², and the other carries p². If the edge is Type II, d≡−x (mod e). Its inverse is
```
(x, p(d+x)/e, p(d'+x)/e).
```
Here both remaining denominators are scaled by p and the hyperbola is (e(y/p)−x)(e(z/p)−x)=x². Every displayed denominator is positive and integral: x and p are units modulo e, and the complementary factor has the required congruence by the product relation. These maps also apply at e=1 with ordinary divisibility.

## Sharp obstruction capacity in each coset

Let t be the order of a and J=⟨a,b⟩. Each coset of J has the same graph. The **exact maximum cloud capacity if neither type occurs** is its usual independence number (not an assertion that a divisor cloud realizes every independent set):
```
b outside <a>:     t     if t is even,  t−1    if t is odd.
b inside <a>:      t/2   if t=2 mod 4, t/2−1  if t=0 mod 4.
```
In the first case there are two length-t rails with corresponding rungs. At even t the alternating choices meet the half-size bound; at odd t each rail loses at least one half unit, and two nonadjacent alternating selections on opposite rails attain t−1. At t=1 the a-loops force zero. In the second case b is the unique involution in the cyclic rail and joins antipodal vertices. A half-cycle independent set must alternate and so is feasible exactly when t/2 is odd. For t divisible by four, choose even indices in the first half and odd indices in the second half, excluding the very last index; this attains t/2−1. This is the precise graph-geometric gain beyond a crude half-density criterion.

Example: p=23, x=9 gives e=13, a=3 of order three, and S={1,3,9} occupies one whole triangular rail of a triangular prism. The graph capacity is two, not half its six vertices. No b-edge occurs, but 1→3 is an a-edge. Taking u=3,v=1 gives d=27,d'=3 and reconstructs denominators (9,18,138). This is a demonstration of the sharpened row test, not a new solvable congruence family.

**What could push toward the conjecture:** force a cloud to exceed the applicable coset capacity or force its edge directly, for at least one x in the narrow search window of every hard prime. The graph answer alone supplies no lower bound on that cloud's population. Compare the preserved-sidecar warning from the [old arithmetic-seam case study](https://github.com/eliottcassidy2000/math/blob/211c26fe3126bd697991ccce8e493ba123d4ca80/05-knowledge/results/arithmetic_seams_20260921_dynamics.md): a quotient can forget a sign and an order, so retain both a and b and the actual u,v representatives. The Type I/II row counts should not be confused with a verified solution bound.

## Replay

Checks 6,903 rows for primes ≤400 against the direct factor test. There are 109 rows where a ladder capacity certifies an edge in some coset without that same coset exceeding half occupancy. This count includes trivial a-loops; neither is a census of solutions up to ordering.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function divs(x){const A=[];for(let i=1;i*i<=x;i++)if(x%i===0){A.push(i);if(i*i!==x)A.push(x/i);}return A;}
const isPrime=p=>p>1&&divs(p).length===2;
let rows=0,typeI=0,typeII=0,strong=0,example=[];
for(let p=5;p<=400;p++)if(isPrime(p))for(let x=Math.ceil(p/4);x<=3*p/4;x++){
 const e=4*x-p;if(e===1)continue;
 const S=new Set(divs(x).map(y=>y%e)),t0=(((-p)%e)+e)%e,U=[];
 for(let z=1;;){U.push(z);z=z*t0%e;if(z===1)break;}
 const t=U.length,inner=U.includes(e-1),H=new Set(inner?U:U.concat(U.map(y=>e-y)));
 const alpha=inner?t/2-(t%4===0):t-(t%2);
 const visited=new Set();let detect=false,afterHalf=false;
 for(const u of S)if(!visited.has(u)){
  let count=0;for(const z of H){const k=u*z%e;visited.add(k);count+=S.has(k);}
  if(count>alpha){detect=true;if(2*count<=H.size)afterHalf=true;}
 }
 const I=[...S].some(y=>S.has(y*t0%e)),II=[...S].some(y=>S.has(e-y));
 if(detect&&!I&&!II)throw Error('graph threshold');
 const Sq=divs(x*x),i0=Sq.some(d=>((d+p*x)%e)===0),ii0=Sq.some(d=>(d+x)%e===0);
 if(I!==i0||II!==ii0)throw Error('wrong type');
 if(afterHalf){strong++;if(example.length<15&&t>1)example.push({p,x,e,t,inner,alpha,I,II,S:[...S]});}
 rows++;typeI+=I;typeII+=II;
}
console.log({rows,typeI,typeII,strong,example});
```
