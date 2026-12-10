# Reserving the 8- and 16-grade Fermat switches inside Carmichael rails

Let D be the odd part of a totient, and let m be any
odd minimum, with `φ(m)=2^a D` and a the first occupied
grade. The [earlier Fermat bank](cauchy_carmichael_fermat_switch_banks_20261210.md)
used 257 and 65537 as independent weights 8 and 16
when they did not divide D. They can remain available
even when both divide D, including at some substantially
higher valuations. These are later-grade guarantees,
not an unconditional first-gap theorem.

## 1. Small anchors at valuation one

If m contains at least one of 3, 7, 13, 19, and
`v_257(D),v_65537(D)≤1`, then **neither 257 nor 65537
divides m**. Here is a mixed exchange that proves it.

Let f be either large Fermat prime, of weight W=8 or 16.
One copy in m is impossible by deletion, and three
copies would already contribute too much to the f-row.
Thus the only possibility to rule out is f². For a squared
anchor, divide out one copy of the anchor while retaining
its support, remove f², and insert a prime
`p=1+2^w f B` with B the anchor itself. For a singly
occurring anchor q, remove it entirely as well as f²;
then choose B equal to the odd part of q−1. The prime p
cannot already be selected because f² alone saturates
the f-row of D. Either move preserves the odd part and
lowers the grade by the table below.

| Odd debit B | Anchor cases | Actual prime for f=257 (grade) | Actual prime for f=65537 (grade) |
|---|---|---:|---:|
| 3 | squared 3, or single 7 or 13 | 1543 (1) | 50332417 (8) |
| 7 | squared 7 | 230273 (7) | 917519 (1) |
| 9 | single 19 | 74017 (5) | 2359333 (2) |
| 13 | squared 13 | 26729 (3) | 1703963 (1) |
| 19 | squared 19 | 9767 (1) | 39846497 (5) |

A single 3 is never in a minimum because it can simply
be removed. For the single 7 or 13 with f=65537, grade 8
is still below the removed grade W+v₂(q−1). All listed
primes have distinct labels from the primes being removed.

## 2. Saturation certificates at higher valuations

More generally let a collection of anchors q have known
spare powers `q^(1+e_q) | m`. For f selected at exponent
t+1, take any B dividing the spare product `∏ q^e_q`,
and a certified prime `p=1+2^w B f^t` with w<W. If p
were absent, remove the entire f-power, debit B without
dropping any anchor, and insert p; the grade changes by
w−W<0. Hence every such p must already be selected.
If c_t of them are certified, this forces the row
inequality `v_f(D)≥t(1+c_t)`, since the original f-power
and all these descendants each contribute t. The test is
not assuming the counted primes are squared.

The exact replay below gives these sufficient valuation
caps for both large Fermat primes to be absent:

| Selected anchor powers in a minimum | max v_257(D) | max v_65537(D) |
|---|---:|---:|
| 3² and 7² | 3 | 8 |
| 3², 7² and 13² | 9 | 11 |
| 3², 7² and 19² | 13 | 8 |
| 3³, 7² and 13² | 13 | 17 |
| 3³, 7² and 19² | 18 | 21 |

The caps are conservative, not maximal. They come from
the minimum of `t(1+c_t)`; once t reaches the current
minimum, subsequent t cannot lower it.

~~~js
function mod(a,e,n) {
  let v=1n;
  for(;e;e>>=1n,a=a*a%n) if(e&1n) v=v*a%n;
  return v;
}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function lucas(n,F) {
  for(const a of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,
                 31n,37n,41n,43n,47n,53n]){
    if(mod(a,n-1n,n)!==1n) return false;
    if(F.every(q=>gcd(mod(a,(n-1n)/q,n)-1n,n)===1n)) return true;
  }
  return false;
}
function cap(A,f,W) {
  let H=[1n];
  for(const [q,e] of A) for(const B of H.slice())
    for(let i=1;i<=e;i++) H.push(B*q**BigInt(i));
  let bound=100;
  for(let t=1;t<bound;t++){
    let count=0;
    for(const B of H) for(let w=1;w<W;w++){
      const p=1n+(1n<<BigInt(w))*B*f**BigInt(t);
      const F=[2n,f,...A.map(([q])=>q).filter(q=>B%q===0n)];
      if(lucas(p,F)) count++;
    }
    bound=Math.min(bound,t*(1+count));
  }
  return bound-1;
}
for(const [e,s,x,y] of [[1,0,3,8],[1,13,9,11],[1,19,13,8],
                         [2,13,13,17],[2,19,18,21]]){
  const A=[[3n,e],[7n,1]];
  if(s) A.push([BigInt(s),1]);
  if(cap(A,257n,8)!==x||cap(A,65537n,16)!==y)
    throw Error("valuation certificate");
}
for(const [B,n1,n2] of [[3,1543,50332417],[7,230273,917519],
                         [9,74017,2359333],[13,26729,1703963],
                         [19,9767,39846497]]) {
  const S=[3n,7n,13n,19n].filter(q=>BigInt(B)%q===0n);
  if(!lucas(BigInt(n1),[2n,257n,...S])||
     !lucas(BigInt(n2),[2n,65537n,...S])) throw Error("anchor");
}
~~~

## 3. A 32-grade block, with examples and limitations

If also `v_5(D),v_17(D)≤1`, both 5 and 17 are absent
from a minimum by the usual cheaper square replacements.
Thus from any anchored minimum satisfying either certificate
one obtains all grades `a,a+2,…,a+30` by independently
adjoining the four absent primes of weights 2,4,8,16.

If there is also a grade-one switch from the same minimum
not introducing any of those four primes, the two bases
give the entire consecutive block `a,…,a+31`.
For example this applies in any of the
[established bounded-row or support cases](riemann_carmichael_7_row_fan_and_support_bound_20261210.md)
when the minimum meets a reservation condition above:
the cited certificate guarantees one of its explicit
unit switches, and none introduces 5, 17, 257 or 65537
(the cascade children are grade one, or the seed switch
introduces 7, 13 or 19). The same reasoning applies to
any other proved grade-one switch with the stated avoidance.

For an exact example put `D=3⁵·257·65537=4092851187`.
The prime `p=2728567459=1+2D/3` has Lucas witness 3
with complete predecessor prime factors 2,3,257,65537.
The odd integer `9p` is at grade two and is a minimum:
the only possible grade-one preimage must use a prime
with debit D, since neither large Fermat row can be
supplied by its own grade-one label (and 3 alone cannot
supply them). But `1+2D=8185702375` is divisible by 5.
Replace 9 by 3·7 to give grade three. Both bases omit
the four bank primes, so the odd fiber occupies every
grade 2 through 33 even though both large Fermat primes
divide D.

The anchor hypothesis cannot simply be dropped from a
blanket statement. At D=257 the minimum is 257² at grade
8, and grade 16 is empty. The possible nontrivial
predecessor carriers through grade 16 are
`1+2^w·257`, w=1,…,16; corresponding proper factors are
`5,3,11,3,5,3,67,3,5,3,7,3,5,3,1123,3`.
Without a carrier the row requires 257²; weights 1,2,4
cannot add to 8, and the next available pure-power
Fermat weight is 16. This is a higher gap,
not a missing **first** step or a Carmichael counterexample.
