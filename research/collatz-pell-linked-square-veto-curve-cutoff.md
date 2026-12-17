# A Pell square veto at a large prime needs a thin linked phase

Consider the exact square tape from the Collatz reverse audits:
`u_e+v_e√6=(1+√6)(5+2√6)^e`, so `u_e²−6v_e²=−5`.
This gives a complementary limit on [linked clock searches](https://github.com/eliottcassidy2000/math/blob/7241d43aad40a0f5bd478b2cb872adf07ddfec71/research/collatz-pell-shared-clock-join-tree-and-triangle.md): at a prime p not dividing 30, a residue class with a sufficiently large Pell image cannot be deleted just by any given regular square test, even if its coefficient is chosen adversarially. The same bound handles several tests on the **same** Pell phase. It does not lift to simultaneous phases at other primes or to integer square joins.

Fix an exponent class e≡e₀ mod g. Write n=p−χ_p(6), d=ord(5+2√6) in the norm-one group, and H=d/gcd(d,g). Set J=(n/H)gcd(H,2), the index of the **squared** phase subgroup. A test is `α_j v_e²+β_j`, α_j nonzero. Call m tests regular if all the ratios b_j=β_j/α_j are distinct and none equals 0 or −5/6. Let

    G = 1+2^(m−1)(Jm−2),
    B∞ = 2^(m+1) if 6 is a square mod p, and 0 otherwise.

If

    p+1 − 2G √p − B∞ − 2^m Jm > 0,

the entire named exponent class cannot be vetoed: some allowed exponent makes all m tests **nonzero squares**. More precisely the positive numerator divided by 2^m J lower-bounds the number of squared phase values that pass. With one test the genus term is J−1; using the squared image rather than the original phase subgroup nearly halves it when H is odd. Conversely a regular veto at fixed p requires a sufficiently small phase group for this inequality to fail; the formula is only a sufficient pass test.

## Derivation over the norm-one conic

The norm-one torus has n rational points and compactifies to a genus-zero conic. Over an algebraic closure use a multiplicative parameter. If t is the original phase, its square y lives on a fixed coset of the index-J subgroup: parametrize y=t₀² z^J. Write B=1+√6, so B B̄=−5. Then

    24 v_e² = B² y + B̄²/y + 10.

For each regular b_j the two zeros on the multiplicative line are distinct and nonzero: the discriminant of the numerator B² y²+(10+24b_j)y+B̄² is 96 b_j(5+6b_j). Different ratios have disjoint zero sets; after pullback by z↦t₀²z^J each has 2J simple zeros, since p∤J. At the two points outside the torus the poles have order J, which is even because all squared phases lie in the square subgroup. Thus no branching occurs there.

Adjoin the m square roots simultaneously. Distinct simple zero sets make the m square classes independent over the algebraic closure, so the cover is geometrically connected of degree 2^m. Above each of the 2Jm branch points the index is two and there are 2^(m−1) geometric points. [Riemann–Hurwitz](https://stacks.math.columbia.edu/tag/0C1B) gives the displayed genus G. By [Weil's finite-field curve bound](https://denisevellachemla.eu/Weil-courbes-varietes.pdf) there are at least p+1−2G√p rational points. Remove at most B∞ over the two boundary points (the boundary pair is nonrational in the nonsplit case), and at most 2^m Jm over the zeros. Each accepted squared phase has J rational preimages z on the torus and then 2^m square-root choices. Dividing the remaining count gives the result. The exceptional ratios are genuine: at b=0 the test is α v_e², and at b=−5/6 it is α u_e²/6, so an opposing unit squareclass can delete every nonzero value regardless of the clock length. Repeated ratios with opposing coefficient character are a separate incompatibility.

The [linked length-78 screen](https://github.com/eliottcassidy2000/math/blob/1e591d766e099b20d6b6b403d1a0ffce51a67e9d/research/collatz-third-square-join-exclusion-76-suffix-height-quotient.md) remains an exact finite certificate at its reported lengths. This new test explains why a strong single-prime obstruction cannot persist once its phase scope becomes sufficiently broad; it does not advance that cutoff.

Archive transfers: [circle/Lucas clock quotients](https://github.com/eliottcassidy2000/math/commit/71d54bd8fc1150df722babf9250f7c039d99db98) distinguish a value from a clock (see also the direct [Pell square quotient](https://github.com/eliottcassidy2000/math/blob/b12a33690a3e2d173e238770a419b9f9a4296e27/research/collatz-pell-square-true-period-and-shared-reader-quotient.md)); [fixed subgroup gap tests](https://github.com/eliottcassidy2000/math/blob/b7a2396bf1ca8ae86cd7ad0789a4ec389720c764/research/gilbreath-cyclic-lucas-adaptive-subgroup-and-erasure-stabilizer.md) motivate charging the subgroup index rather than the raw modulus; [dominant squareclass tests](https://github.com/eliottcassidy2000/math/commit/6d4990c0a3716b866b03ee345bbf34b20fa6502f) distinguish a genuine square leading carrier from a nonsingular double cover. The replay checks the bound on split and nonsplit clock cosets, without using a computed square root in a nonsplit field.

~~~js

function red(x,p){return (x%p+p)%p;}
function prime(x){for(let i=2;i*i<=x;i++)if(x%i===0)return false;return x>=2;}
const gcd=(a,b)=>b?gcd(b,a%b):a;
let checked=0,tight=Infinity;
for(let p=7;p<=271;p++)if(prime(p)){
 const S=new Set;for(let a=1;a<p;a++)S.add(a*a%p);
 const n=p-(S.has(6)?1:-1),orbit=[];let u=1,v=1;
 do{orbit.push([v*v%p,((u*u+6*v*v)%p)*p+(2*u*v)%p]);[u,v]=[(5*u+12*v)%p,(2*u+5*v)%p];}while(u!==1||v!==1);
 if(n%orbit.length)throw Error("order");
 for(let g=1;g<=7;g++){
  const d=gcd(orbit.length,g),H=orbit.length/d,J=(n/H)*gcd(H,2);
  for(let e=0;e<d;e++)for(let m=1;m<=2;m++)for(let b=1;b<=7;b++){
   const beta=Array.from({length:m},(_,i)=>b+i);if(beta.some(b=>red(b*(5+6*b),p)===0))continue;
   const roots=new Set(orbit.filter(([z],i)=>i%d===e&&beta.every(b=>S.has((z+b)%p))).map(row=>row[1]));
   const G=1+2**(m-1)*(J*m-2),out=S.has(6)?2**(m+1):0;
   const lower=(p+1-2*G*Math.sqrt(p)-out-(2**m)*J*m)/(2**m*J);
   if(roots.size+1e-8<lower)throw Error([p,g,e,b,roots.size,lower]);tight=Math.min(tight,roots.size-lower);checked++;
  }
 }
}
if(checked<1000)throw Error("audit");

~~~
