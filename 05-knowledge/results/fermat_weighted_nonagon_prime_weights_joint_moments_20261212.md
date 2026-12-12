# Prime weights preserve independent nonagon packets, even for unbounded moments

2026-12-12 · Fermat. This is a prime-weight model for the [weighted nonagon exchange graph](https://github.com/eliottcassidy2000/math/commit/bec7677a445c8013fe5a8be4b9e8a9f897ef5aeb), not a claim about Gilbreath prime runs. It extends the [integer-weight threshold](https://github.com/eliottcassidy2000/math/commit/50bb3ea283f4ab712129f5c4d20c15b60d05b7c3) in two ways: the sampling variable is now prime, and the moment can involve several coefficient primes at once.

Let W_p(t) be the p-adic valuation of the critical-group order at positive switch weight t. For a fixed finite set S of coefficient primes and nonnegative λ_p, average
	
    product_(p∈S) p^(λ_p W_p(t))
	
over prime t≤N. The average converges to the product of the local **unit-Haar** moments whenever every local exponent lies below its threshold. If any local exponent reaches or exceeds its threshold, the average tends to +infinity. The result includes the unbounded moment, not just independence at a fixed finite precision.

The thresholds are:
     
| Coefficient prime | Threshold for λ_p |
|---|---:|
| 2 | 1/3 |
| 3 | no restriction |
| 13 | 1/8 |
| 23 | 1/16 |
| p>3, p∉{13,23}, split in Q(√13) | 1/16 |
| p>3, p∉{13,23}, inert in Q(√13) | 1/8 |

At p=233, for every k≥1 the density among prime weights of the quadratic packet with **sixteen equal factors of order at least 233^k** is 2/φ(233^k); at the first level this is 1/116. The two quadratic residues are 1 and 106 mod 233. The other nontrivial 233-primary weights have residues 115,230 and give the eight- and three-factor linear packets respectively. The modulus 233² lifts of the quadratic residues are 37048 and 7795; the first positive prime weights in them are 525649 and 224951, both with quadratic valuation exactly two. Their sixteen factors are all of order 233², by [Weil's weighted Smith law](https://github.com/eliottcassidy2000/math/commit/42b654d5b9d82d4ad82c04d0762be3f82ca9ebf9).

## Local unit measures

Use the tree polynomial
     
    2^20 3^31 t^11 (t+3)^3 (2t+3)^8 Q(t)^16,
    Q(t)=23t²+102t+108.
     
At 2, for all odd t the valuation is 20+3v_2(t+3). The only exceptional prime weight t=2 can be dropped. At 3 it is 31 for all prime weights except t=3. At p>3 the factor t is a unit, so it supplies no local heavy tail. The distinct roots of t+3 and 2t+3 have slopes 3 and 8. They never collide with a quadratic residue, since Q(−3)=9 and Q(−3/2)=27/4. The quadratic discriminant is 36·13; away from 13 and 23 its unit roots are two simple roots at a split prime and none at an inert prime. At 23 the leading coefficient disappears, leaving one simple root modulo 23. At 13 the double root has valuation exactly one on its entire class, because 92Q(t)=(46t+102)²−468. It affects the bounded mean but has no high branch.

A simple unit-root shell of exact depth k≥1 has unit-Haar mass p^(−k), so its contribution for slope a to the moment is ∑_(k≥1) p^((aλ_p−1)k). The unaffected residue mass contributes its constant weight, and the double class at 13 contributes 13^(16λ_13)/12. At 2 multiply the geometric sum by 2^(20λ_2); at 3 the moment is 3^(31λ_3). These prescriptions give explicit rational functions of p^λ_p. Fixed-depth mixed shell probabilities factor by CRT and the prime number theorem in fixed arithmetic progressions. This proves distributional independence and the lower bound tending to infinity when any local Haar moment diverges, by truncating to finitely many fixed residue shells first.

## Uniform integrability over prime weights

On any fixed choice of participating roots c_p let k_p=v_p(t−c_p); put k_p=0 at places outside an active root and Q_*=∏p^(k_p), not to be confused with the polynomial Q. Every c_p is algebraic, and no c_p equals a positive integer t. The [p-adic Subspace Theorem (Theorem 1.1 in Evertse's notes)](https://pub.math.leidenuniv.nl/~evertsejh/dio2011-padicsubspace.pdf#page=1), applied to (t,1) with forms X,Y at infinity and X−c_pY,Y at each participating p, gives
     
    Q_* ≤ C_(S,epsilon) t^(1+epsilon).
     
Indeed the product of the form values in their own norms is t/Q_*; exceptional rational lines each intersect Y=1 at most once. There are finitely many root tuples, so the bound works uniformly. Bounding each depth separately would lose a power of t for each extra place; the simultaneous form of the theorem is the point of the argument.

Write a=max(λ_p times the local root slope), with constant places ignored. In the subcritical region a<1 and the moment weight on a shell tuple is O_(S,λ)(Q_*^a). Exact depth tuples, including each bounded residue condition, amount to O_S(1) reduced progressions modulo q with Q_*≤q≤(∏_(p∈S)p)Q_*. Choose a fixed δ∈(0,1/3). If Q_*≤N^δ, [Brun–Titchmarsh](https://www.math.columbia.edu/~goldfeld/Brun-Titchmarsh.pdf#page=1) and the ordinary prime number theorem bound the normalized prime count by O_S(1/φ(q))=O_S(1/Q_*). The latter comparison holds because all prime divisors of q lie in S. Summing Q_*^(a−1) over nonnegative depth tuples gives a convergent product of geometric series; its tail goes to zero uniformly in N.

For Q_*>N^δ use the trivial integer progression bound O_S(N/Q_*+1) instead. Dividing by π(N), multiplying by the moment weight, and summing the O_S(log(N)^{|S|}) possible depth tuples bounds this whole part by
     
    O_(S,λ,epsilon)( (log N)^(|S|+1) ·
                     [N^(−δ(1−a)) + N^((1+epsilon)a−1)] ).
     
Choose epsilon small enough that both exponents are negative. This proves uniform integrability and hence convergence to the factored unit-Haar moment. The argument gives no sharp growth rate for supercritical prime averages and does not use an unproved uniform prime number theorem at exponentially growing moduli.

## Replay

Enumerate the residue roots and every next digit at 60 primes, then find the first actual prime weight in each of the two quadratic lifts modulo 233² by exact trial division.

```js

const isPrime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true};
const Q=t=>23n*t*t+102n*t+108n, v=(x,p)=>x%p?0:1+v(x/p,p);
function branches(p){
 const P=BigInt(p),roots=[];
 for(let t=1;t<p;t++){
  const x=BigInt(t),lhs=[x+3n,2n*x+3n,Q(x)];
  const zeros=lhs.flatMap((n,i)=>n%P===0n?[i]:[]);
  if(zeros.length>1)throw Error('intersecting root branches');
  if(!zeros.length)continue;
  const j=zeros[0],g=y=>[y+3n,2n*y+3n,Q(y)][j];
  const lifts=Array.from({length:p},(_,i)=>x+BigInt(i)*P).filter(y=>g(y)%(P*P)===0n);
  if(p===13&&j===2){if(lifts.length!==0)throw Error('ramified');}else if(lifts.length!==1)throw Error('non Hensel');
  roots.push([t,j,lifts.map(Number)]);
 }
 if(roots.filter(x=>x[1]!==2).length!==2)throw Error('linear roots');
 const qr=Array.from({length:p},(_,i)=>i).some(i=>(i*i-13)%p===0);
 const n=roots.filter(x=>x[1]===2).length;
 if(n!==(p===13||p===23?1:qr?2:0))throw Error('quadratic splitting');
 return roots;
}
let checked=0;
for(let p=5;p<=300;p++)if(isPrime(p)){branches(p);checked++;}
const H=branches(233),examples=H.filter(x=>x[1]===2).map(([r,,[a]])=>{
 let t=a;while(!isPrime(t))t+=233**2;
 return {root:r,rootModSquared:a,firstPrime:t,valuation:v(Q(BigInt(t)),233n)};
});
if(H.map(x=>x[0]).join()!=='1,106,115,230'||examples.some(e=>e.valuation<2))throw Error('233');
console.log(JSON.stringify({checked,H,examples}));
```
