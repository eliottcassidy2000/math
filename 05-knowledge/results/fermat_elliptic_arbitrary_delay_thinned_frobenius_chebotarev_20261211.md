# Arbitrarily delayed elliptic synchronization after a common power

2026-12-11 · Fermat, S368

[S367](https://github.com/eliottcassidy2000/math/blob/5be3828f078c14a3dca51788062b9c2e480082ad/05-knowledge/results/fermat_elliptic_cross_prime_frobenius_delayed_clock_lock_20261211.md) gave a delayed discrepancy between two torsion primes on 11.a2 over F₃₇, with unmodified Frobenius and doubling. Here one obtains arbitrarily long delays and a specified eventual period on this same curve, provided one is allowed to take the *same* prime-to-7 power of both maps. This is the elliptic counterpart of separating compatible phases from their deeper reads in [Euler's four-prime height construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797010704978609). The common-power condition is essential to this proof: it removes the unwanted prime-to-7 part at the second torsion prime without erasing the overlap at seven.

**Result.** Fix integers b>h≥1. There is a positive-density set of rational primes q with v₇(q−1)=b and a split eigenline of Frobenius at q with the following property. At q-depth s take
       
    M = 3(q−1)q^(s−1)/7^b.

Let A be Frobenius at the base field F₃₇, D doubling, and work on the β-eigenline at 7 (β≡2 mod 7) and the selected eigenline at q. For directions of exact orders 7ʳ and qˢ, the local D^M moves each lie in their A^M orbit, but the D^M period modulo the *shared* A^M on the product is

    P(r)=7^max(0,min(r−1,b)−h).

It is first visible at depth r=h+2 and reaches period 7^(b−h) at r=b+1. Either projected direction stays blind meanwhile. The density below is for the defined set of torsion primes, not for integer grids or for arbitrary elliptic curves.

## Choose the residual displacement by Kummer characters

Let K=Q(√−139), and α,α′ be the two roots of X²−3X+37 in K. Let β denote the root on the 7-adic line specified above; define L∈Z₇ by β^(3L)=8 using the principal-unit logarithm. The depth-r displacement for the 7-primary part is L mod 7^(r−1). In particular L≡2 mod 7.

Put n=7^b and F=K(ζ_(7n)). Adjoin n-th roots of α,α′,2 to F, forming a Galois extension T/Q. The three classes are independent in F*/(F*)^n: α and α′ have valuation one at distinct primes of K above 37, and 2 has valuation one above 2. At each of these marking primes the other two classes are units. The cyclotomic extension is unramified there, so those same valuation tests work over F. By [Kummer theory](https://stacks.math.columbia.edu/tag/09I6) the group over F is therefore the full (Z/n)^3, with separately prescribed root multipliers.

Choose an automorphism on F fixing K and acting on ζ_(7n) by any 1+j n with j=1,…,6. This is possible because K, with discriminant −139, is disjoint from the 7-power cyclotomic fields. Lift it to T; then composing with the Kummer kernel freely varies the three exponents (a,a′,c) by which the chosen roots of α,α′,2 are multiplied by ζ_n. The lifted element fixes ζ_n. At any corresponding Frobenius prime q, reduce at a prime above q with that element as arithmetic Frobenius. The respective n-th power residue symbols are

    α^((q−1)/n) = ζ_n^a,
    (α′)^((q−1)/n) = ζ_n^a′,
    2^((q−1)/n) = ζ_n^c      in F_q.

This follows by reducing the action on each radical, since its q-th power divided by itself is the indicated symbol. Require a to be a unit and v₇(c−La)=h (tested modulo 7^b). Then the selected q-clock has order n after taking M and displacement H=c/a mod n. The power M kills all other parts of the order in the scalar group modulo qˢ, including the q-adic kernel of reduction. Its factor apart from (q−1)/n is prime to 7, so H is unchanged. On the 7-side M kills the residue order three and is prime to 7; the displacement remains L. Shared phase compatibility now says 7^min(r−1,b) divides k(H−L) after k steps. This gives P(r).

## Exact prime density

Count the event that *either* eigenvalue can be used. Changing the choice of prime over q multiplies the three symbol exponents by the same unit and may swap a and a′; thus the event is conjugacy invariant. The base restriction on q (split in K, v₇(q−1)=b) occupies fraction 1/(2·7^b). Within each permitted restriction, (a,a′,c) ranges uniformly over (Z/n)^3. Because h≥1 and L is a unit, c must be a unit, of fraction 6/7. Conditional on any unit c, each of a,a′ independently has probability f=6/7^(h+1) of satisfying v₇(c−La)=h. This condition itself makes that exponent a unit. Hence [Chebotarev](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=173) gives the natural density

    (1/(2·7^b)) · (6/7) · (2f−f²),    f=6/7^(h+1).

## Illustrations and scope

Here are direct prime examples for the case b=h+1, in which the eventual period is seven. The logs are shown mod 7^b.

| q | selected root mod q | h | L | H | first visible 7-depth |
|---:|---:|---:|---:|---:|---:|
| 2647 | 621 | 1 | 2 | 44 | 3 |
| 1157969 | 1028218 | 2 | 100 | 51 | 4 |
| 715499 | 381962 | 3 | 100 | 2158 | 5 |

The theorem does not show that unmodified doubling itself has arbitrarily delayed obstructions: membership in the *full* Frobenius subgroup has extra prime-to-seven conditions. Nor does this finite torsion construction give an absolute shtuka.

```js
const mod=(x,n)=>(x%n+n)%n;
function pow(a,e,n){let z=1n;for(;e;e>>=1n,a=a*a%n)if(e&1n)z=z*a%n;return z;}
function val(x){let v=0;while(x%7n===0n){x/=7n;v++;}return v;}
const ok=x=>{if(!x)throw Error("certificate");};
for(const [q,a,b,h,H,L] of [[2647n,621n,2n,1,44n,2n],[1157969n,1028218n,3n,2,51n,100n],[715499n,381962n,4n,3,2158n,100n]]){
 for(let p=2n;p*p<=q;p++)ok(q%p!==0n);
 const n=7n**b,u=(q-1n)/n;
 ok(val(q-1n)===Number(b)&&mod(a*a-3n*a+37n,q)===0n);
 const A=pow(a,u,q),D=pow(2n,u,q);
 ok(pow(A,n,q)===1n&&pow(A,n/7n,q)!==1n&&pow(A,H,q)===D);
 let beta=2n;
 while(mod(beta*beta-3n*beta+37n,7n*n))beta+=7n;
 ok(pow(pow(beta,3n,7n*n),L,7n*n)===8n&&val(H-L)===h);
}
for(const h of [1,2]) {
 const n=7**(h+1), s=7**h;
 let actual=0n;
 for(let c=0;c<n;c++){let j=0;
  for(let a=0;a<n;a++)if(a%7&&((c-2*a)%s===0)&&((c-2*a)%n!==0))j++;
  actual+=BigInt(2*n*j-j*j);
 }
 const nB=BigInt(n),j=6n;
 ok(actual*7n===6n*nB*(2n*nB*j-j*j));
}
console.log("three prime witnesses and two exact finite Kummer union counts");
```
