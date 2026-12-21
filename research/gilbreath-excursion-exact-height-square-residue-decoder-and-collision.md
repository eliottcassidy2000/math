# Exact excursion height decodes the cheap chart, gives a short sign list typically, but can collide

Complements [Euler's inverse-product decoder in the critical window](https://github.com/eliottcassidy2000/math/blob/c1fc7bcfd1d7e4b8ab18193d9c91df5e42b194fb/research/euler-gilbreath-critical-moment-exact-height-decodes-signs.md), [the free-sign optimal height theorem](https://github.com/eliottcassidy2000/math/blob/ed22c19dd7be36601deb7ce2b3d4c677c16c3f1d/research/gilbreath-excursion-marked-height-two-residue-asymptotic-constants.md) and [random marked-height moments](https://github.com/eliottcassidy2000/math/blob/ea844bbdf6fe17da3b83683694a35a6d0bc7bfe7/research/gilbreath-excursion-random-sign-height-half-normal-and-extreme-moments.md).

There is a second, opposite decoding regime: **every cheap feasible marked lift with m≤2√Q is uniquely determined by its exact integer height**, regardless of which sign profile is chosen and regardless of minimality. Between the two decoding regimes the scalar gives a surprisingly short list of candidates under the uniform sign law. Global injectivity is not automatic: an explicit admissible prime bank (coprime to10) already has a collision.

## 1. Square residue decoder near the cheap optimal scale

Recall A=2m−C, B=2m+C, 0<C<m/2, Q|(4m²−C²), and gcd(m,Q)=1. For fixed Q and exact feasible m put R=4m² mod Q (least nonnegative). Every possible C satisfies
```
C²=R+jQ,    0<C²<m²/4.
```
Given C, every local sign is recovered by testing p|(2m−C) versus p|(2m+C) for the supplied prime factors p of Q. Exactly one is divisible because gcd(m,Q)=1. Thus:
* If m≤2√Q, the permitted interval for C² has length at most Q, hence R itself must be the unique positive square. Recover C by one integer square root.
* At arbitrary m enumerate integers j≥0 within the displayed interval and test for a perfect square. This lists every feasible marked lift at height m, and all profiles for which m is minimum are a subset, filterable using Euler's exact divisor optimization.
* The list length is at most ceil(m²/(4Q)). In particular if two different profiles share a feasible height, m>2√Q. This also follows directly from Q|(C²−C'²), with |C²−C'²|<m²/4.

This is a literal difference-of-squares signed seam: the residue of the squared defect, not the real valued height limit, is the missing readout. The free-sign optimal profiles eventually all lie in this cheap unique regime, since their minimum height is asymptotic to sqrt(Q)/2 or sqrt(3Q)/2.

## 2. The exact scalar keeps almost all sign information under the uniform law

Let n be the number of unforced prime factors and Γ the uniform n-bit sign register, M0=m(Γ) its minimum normalized integer height. Since each observation m leaves at most ceil(m²/(4Q)) possible signs, its conditional Shannon entropy in bits satisfies
```
H(Γ | M0) ≤ E log₂ ceil(m²/(4Q)).
```
Use the proved uniform bound m≤7 max(U,V) and S=log(V/U). The right side is bounded by (E|S|)/log 2+O(1). In the actual growing wheel, σ²=Σ(log p)²∼(14/3)r log r and S/σ tends to a standard Gaussian; the normalized absolute values are uniformly integrable by their bounded second moment. Hence
```
H(Γ | M0) ≤ (sqrt(2/π)/log 2+o(1)) σ = o(n).
I(Γ; M0) = n−o(n) bits.
```
This is a statement about the exact integer minimum, not its coarse half-normal limit. Although typical height exceeds the cheapest one by exp(Θ(σ)), the square-residue list needs only O(σ) additional bits to identify a typical sign register, sublinear in n. More precisely under the uniform law the log of the list upper bound divided by σ is at most |Z|/log2 asymptotically; no claim that every candidate in the square list is realized at minimum height.

The same list approach gives the opposite comparison with the critical moment: there exact high-height decoding by inverse minor product succeeds with probability tending to1; cheap-height decoding succeeds by one modular square root; the middle range admits the short list. Both use the marked Q rather than treating height as an unframed real scalar.

## 3. A genuine exact-height collision beyond the cheap chart

For Q=13·37·47·59=1,333,813, two different prescribed sign profiles have minimum m=11,360:
```
U=22607=13·37·47, V=59:       A=22607, B=22833, C=113.
U=47, V=28379=13·37·59:       A=17061, B=28379, C=5659.
```
Both pairs satisfy all sign coprimality, mod-four and strict ratio requirements. They are **exact minima**, not merely competing feasible lifts: in the first profile A≥22607, so the next possible A is at least45214 and would force m>22607; for A=22607 the least permitted multiple B of59 is 22833. In the second profile B≥28379, so the next multiple B≥56758 forces m>(2/5)56758>11360; at the first B the least permitted A is17061. Both smaller-factor searches use the unique residue modulo4 and gcd condition. The defect-square difference is exactly 24Q:
```
5659²−113²=32,011,512=24·1,333,813.
```
So the two lifts share the same scalar height but not its mixed direction. This is an explicit obstruction to an unconditional universal exact-height injectivity claim across arbitrary supplied prime banks, even when 5 is excluded.

For the specific full excursion bank Q_r (unforced primes through 6r+2), however, exhaustive exact minimum-height census currently finds **no collisions through r=18**, including all 1,048,576 sign profiles at r=18. The finite census is stronger than the cheap/inverse-product decoding regimes; injectivity for all r remains open.

## 4. Replay all exact minimum heights through r=18

```js
function gcd(a,b){while(b){let t=a%b;a=b;b=t}return a}
const mod4=x=>(x%4n+4n)%4n;
function solve(U,V){
 let max=U>V?U:V,min=7n*max;
 for(let t=1n;t*max<4n*min;t++){
  if(V>=U){let B=V*t;if(gcd(t,U)!==1n)continue;
   let a=3n*B/(5n*U)+1n;a+=mod4(-B*U-a);while(gcd(a,V)!==1n)a+=4n;
   let A=U*a;if(A>=B)continue;let m=(A+B)/4n;if(m<min)min=m;
  }else{let A=U*t;if(gcd(t,V)!==1n)continue;
   let b=A/V+1n;b+=mod4(-A*V-b);while(gcd(b,U)!==1n)b+=4n;
   let B=V*b;if(3n*B>=5n*A)continue;let m=(A+B)/4n;if(m<min)min=m;
  }
 }
 return min
}
for(let r=1;r<=18;r++){
 let ps=[];for(let p=3;p<=6*r+2;p+=2){let ok=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){ok=false;break}if(ok&&(p%4===1?r<3*((p-1)/4):r<3*((p-3)/4)+1))ps.push(BigInt(p))}
 let div=[1n];for(let p of ps){let n=div.length;for(let i=0;i<n;i++)div.push(div[i]*p)}
 let Q=div.at(-1),seen=new Set();for(let U of div)seen.add(solve(U,Q/U));
 if(seen.size!==div.length)throw Error("collision "+r);console.log(r,div.length)
}
if(solve(22607n,59n)!==11360n||solve(47n,28379n)!==11360n)throw Error("collision replay");
```

The dictionary: the earlier Pythagorean difference-of-squares identity is now the exact cheap-lift decoder; the K4 mixed-direction/lattice residue explains why two large lifts can collide after scalarization; the marked Ferrers multiplication table retains a supplied prime list, so the decoder is subproduct recovery rather than general factoring. This is an arithmetic tensor information test of the same-frame height, not an absolute-shtuka construction or a proof of actual prime adjacency.
