# The golden quintic rail gives a two-clock prime-wheel law

The [polynomial checkpoint criterion](https://github.com/eliottcassidy2000/math/blob/3ff7b839d2383b3a4d908110fda82de920934e4b/research/gilbreath-polynomial-prime-checkpoint-cubic-permutation-wheel.md) asks whether some prime sees every residue of a rail polynomial. The next nonmonomial family after cubics has an exact addition/multiplication dictionary. For D_d the Dickson polynomial determined by
```
D_0(X,a)=2, D_1(X,a)=X, D_(d+1)=X D_d−a D_(d−1),
D_d(t+a/t,a)=t^d+(a/t)^d,
```
the same recurrence is the trace of the marked determinant-a companion matrix, and the lift t↦t^d is a literal map on two cyclic clocks. In particular the quintic is D₅(X,a)=X⁵−5aX³+5a²X.

**Exact image sizes.** For odd p, odd d, and a nonzero mod p, put g₋=gcd(d,p−1), g₊=gcd(d,p+1). Then
```
|D_d(F_p,a)| = ((p−1)/g₋+(p+1)/g₊)/2.
```
Solve t²−Xt+a=0 over F_(p²). Every X∈F_p is represented by t+a/t, where either t lies in F_p* or t belongs to the norm-a torsor t^(p+1)=a. The two clocks have lengths p−1 and p+1. Their dth powers have cardinalities (p−1)/g₋ and (p+1)/g₊ respectively. In each powered set identify t' with a^d/t' to read the output. A value from the two clocks can coincide only at a common root of the same quadratic, where t' lies in F_p and has norm a^d, hence t'^2=a^d. These are precisely the fixed points of the involution. If a is a square, its two square roots already belonged to both original clocks and their dth powers give both fixed points; if not, there are none, since d is odd. Thus the fixed points add one to each separate orbit count when present, but their two duplicates subtract two from the union. This proves the formula. If p divides a instead, D_d=X^d and the image has 1+(p−1)/g₋ elements.

For d=5 and p not dividing a, the image is all p residues exactly when p≠±1 mod 5 (including p=5). At p≡1 mod 5 the count is (3p+2)/5, and at p≡−1 mod 5 it is (3p−2)/5. This is a genuine distinction from the monomial quintic, which has only its split clock and can permute at p≡−1 mod 5 as well. In the signed wedge language, counting orbit images without the shared fixed-point correction makes both exceptional counts wrong.

**Consequence for fixed offset palettes.** For any integer a and any finite set E of K integer cumulative offsets, pick K distinct odd primes congruent to 2 or 3 mod 5 and avoiding divisors of a (if a=0 skip that avoidance). Each permutes the quintic. For every intercept β, assign one prime to each offset e and solve D₅(j,a)≡−β−e at its assigned prime. CRT gives a common checkpoint index j where every offset is divisible by its assigned prime. Therefore any consecutive run of j-indices on which β+D₅(j,a)+e_j are primes larger than all assigned primes has length at most the product of those primes minus one, independently of β and the switching rule for e_j. This is a polynomial-rail theorem, not a claim that the actual Gilbreath wall produces such a rail.

## Small exact replay
~~~js
function D(d,x,a,p){
 let u=2%p,v=x;
 if(d===0)return u;
 for(let j=1;j<d;j++)[u,v]=[v,((x*v-a*u)%p+p)%p];
 return v;
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const prime=p=>{for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true};
for(let p=3;p<=71;p+=2)if(prime(p))
 for(let d=1;d<=15;d+=2)
  for(let a=0;a<p;a++){
   const im=new Set(Array.from({length:p},(_,x)=>D(d,x,a,p))).size;
   const k=a===0?1+(p-1)/gcd(d,p-1):((p-1)/gcd(d,p-1)+(p+1)/gcd(d,p+1))/2;
   if(im!==k)throw Error([p,d,a,im,k]);
  }
~~~
