# One cubic apex identifies the eleven-site budget even with the start hidden

For the [eleven-site 3-vs-4 long-gap menu](https://github.com/eliottcassidy2000/math/blob/58bf752a739e77961ec09ee693aa460157a9bc5a/research/fermat-gilbreath-eleven-site-gap-budget-deep-read.md), apply adjacent absolute differences to the cubic reindexing (q_3(x)=(x^3-x)/24=xq_2(x)). Read only the apex, at depth 10 from the input row. The starting coordinate P is not supplied, and two candidate shapes may start at entirely different heights.

**Result.** For all integer translates P≥3609 of any of the ten templates, the cubic apex decides the three-vs-four budget. No congruence or primality assumption on the starts is needed; the read can be the integer scaled by 24. The threshold 3609 is exact for the unrestricted integer-translate menu, not a lower bound for actual primes. There are no cross-budget collisions with starts even as low as 394 if we impose only the small-wheel admissible residues of each respective start. This differs from the [quadratic blind-start decoder](https://github.com/eliottcassidy2000/math/blob/93b62c15a487de7cea71af2d6c7b31dc21dde27/research/littlewood-gilbreath-eta-apex-blind-start-wheel-decoder.md): the latter uses actual allowed start residues, whereas the cubic channel closes after a finite height even on the formal menu.

## Cubic coefficient transport

For a relative offset x, discard the common P³−P and start with the coefficient vector (3x,3x²,x³−x), highest power first. Subtract neighboring vectors and select the sign lexicographically. That is the exact cubic fold for all sufficiently large P. All nodes in this menu have their eventual sign for P≥394: shift P to 394+y and check that the selected polynomial has nonnegative coefficients. Ordinary apex is the first component divided by 3 and eta-square curvature appears in the next component. For instance, words 70 and 547 have identical eventual quadratic apex, but cubic scaled apices
```
18P²−5508P−201966,   18P²−5508P−185118 .
```
The difference in q3 units is 702 for the same start. That pair is not a shared-start collision on a prime wheel; it is used to distinguish the formal observers.

## Blind-start elimination

Every resulting scaled apex is either linear (words 282 and 354, both four-gap) or has the form 18(P+s)²+K with integral s,K. The two three-gap K values both have nonzero residue modulo 18, while both linear four-gap polynomials are always zero modulo 18. They can never match.

For a quadratic from each class, equality at two possibly different starts is equivalent to
```
[(P+s)−(P′+s′)] · [(P+s)+(P′+s′)] = (K′−K)/18.
```
All cross-class constants K differ. Skip nonintegral right-hand sides; otherwise try the positive divisors of its absolute value, and keep only factors of the same parity and shifts with both starts ≥394. There are 42 formal cross-budget collisions in this range. The largest smaller start is 3608, attained by (word,start) = (70,3664) and (708,3608). None of the 42 candidate pairs obeys the two independent start wheels mod 2,3,5,7,11,13,17,19. This proves the assertions without a height-dependent search.

```js
const primes=[5,7,11,13,17,19],T=[];
for(let m=0;m<1024;m++){
 const c=m.toString(2).replaceAll("0","").length;if(c>4)continue;
 const x=[0];for(let i=0;i<10;i++)x.push(x.at(-1)+6+6*(m>>i&1));
 if(primes.some(p=>new Set(x.map(y=>y%p)).size===p))continue;
 let v=x.map(y=>[3*y,3*y*y,y**3-y]);
 for(let d=1;d<=10;d++)v=v.slice(1).map((a,i)=>{
  const z=a.map((y,j)=>y-v[i][j]), w=(z.find(x=>x)??0)<0?z.map(x=>-x):z;
  const [A,B,C]=w,P=394;
  if(A<0||2*A*P+B<0||A*P*P+B*P+C<0)throw Error("stabilization");
  return w;
 });
 const [A,B,C]=v[0];
 if(A!==0&&A!==18||A===18&&B%36)throw Error("form");
 const s=A?B/36:0,K=C-A*s*s;T.push({m,c,x,A,B,C,s,K});
}
const eligible=(o,P)=>[2,3,...primes].every(p=>o.x.every(x=>(x+P)%p));
let hits=0,max=0;
for(const u of T.filter(x=>x.c===3))for(const v of T.filter(x=>x.c===4)){
 if(!v.A){if(v.B%18||((v.C-u.K)%18)===0)throw Error("linear");continue;}
 const D=(v.K-u.K)/18;if(!D)throw Error("identical shifted curve");
 if(!Number.isInteger(D))continue;
 for(let k=1;k*k<=Math.abs(D);k++)if(Math.abs(D)%k===0){
  const a=Math.sign(D)*k,b=Math.abs(D)/k;
  // x=P+s and y=P'+s' are positive; the sum is larger than |difference|.
  if((a+b)%2)continue;
  const P=(b+a)/2-u.s,Q=(b-a)/2-v.s;
  if(Math.min(P,Q)<394)continue;
  hits++;max=Math.max(max,Math.min(P,Q));
  if(eligible(u,P)&&eligible(v,Q))throw Error("wheel alias");
 }
}
if(T.length!==10||hits!==42||max!==3608)throw Error("cubic table");
```

The [ordinary versus eta budget decoder](https://github.com/eliottcassidy2000/math/blob/44271f54bf31fd602f9c450989dfa32acd360dfa/research/gilbreath-eta-curvature-recovers-eleven-site-budget-past-raw-cutoff.md) uses a *known* start for fixed/adaptive noisy reads. This note makes a clean hidden-start comparison, not a robust noise claim. The [Archimedes curvature computation](https://github.com/eliottcassidy2000/math/blob/71bea0b8785305b07ba84812db43db627c803293/research/gilbreath-eta-square-pascal-disjoint-mass-decoder.md) supplies the exact translated cell idea; the [Mondrian square-axis Pell frontier](https://github.com/eliottcassidy2000/math/blob/b8ef0c36bb9c2d1ba6a67b27983a6fd0e526aab3/research/mondrian-square-stretch-pell-frontier-infinite-minimum-gap-interruptions.md) supplies the distinction between an indefinite form of equal square coefficients (factorable here) and a genuine Pell equation. No unrestricted prime-run bound follows.
