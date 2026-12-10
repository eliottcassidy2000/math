# Fourth-power multipliers of pentatopes need at least three base primes

December 10, 2026. The [three-slot descent for tetrahedra](https://app.slack.com/archives/C0CR5PHT4LR/p1796886676084509) and [prime-power exclusion for all simplex dimensions](https://github.com/eliottcassidy2000/math/commit/757284d0c18a008bbd69d3dcca06a942255f17c2) have a four-dimensional companion: if two positive pentatope numbers have ratio q⁴, with q≥2 an integer, then **q has at least three distinct prime factors**. An exact four-slot CRT sieve also finds no such ratio for q≤1,000,000 of any factorization; only eight candidates passed the slot and size conditions (six after checking the full divisibility).

## Height bound and lost slope

Write positive pentatopes as F(B)/384, where B≥5 is odd and F(X)=(X²−1)(X²−9). Let F(A)=q⁴ F(B) and x=qB. Then F(x)−q⁴F(B)=10q²(q²−1)B²−9(q⁴−1)>0, so A<x. Put δ=x−A≥1. Since F(A)<A⁴ and F(B)/B⁴≥(1−1/25)(1−9/25)>(7/8)^4, we have A>7x/8. Now x≥10, so on the interval [A,x],
    F'(s) > 4(7x/8)^3 − 20(7x/8) > (5/2)x³,
using monotonicity of F' there. Comparing F(x)−F(A)<10q⁴B² yields δ<4q/B. For a sharper unconditional bound, F(x)−F(x−1)=4x³−6x²−16x+9>3x³ at x≥10; the same comparison gives B<10q/3. In particular every one of the four consecutive output factors is less than
    (5/3) q² + 3/2.
They are n,n+1,n+2,n+3 with A=2n+3.

Reduction modulo q gives q|F(δ). If δ≥4, then F(δ) is positive and less than δ⁴, so δ>q^(1/4) and the improved height is B<4q^(3/4). Thus the largest output factor is <2q^(7/4)+3/2. If δ=2, q divides 15. At δ=1 or 3, F(δ)=0 and q is even (A,B odd). Expand the full equality at qB−δ and divide by q, then reduce modulo q. It gives
    q | B(20δ−4δ³),
so the 2-primary part of q is at most 16: the two values of the parenthesis are 16 and −48, and B is odd.

## Four slots exclude two primes outside a finite range

For each p^a exactly dividing q, some one output factor is divisible by p^(4a) when p≥5, and by p^(4a−1) at p=2 or 3. Indeed at most one of four consecutive integers is divisible by p≥5. At p=2 the two even factors are two apart, and at p=3 any repeated factors are three apart; in either case the smaller positive valuation is exactly one. We only use these weaker bounds, not the possible extra valuation from d!.

If q has at most two distinct primes, its largest primary component has size at least sqrt(q), so one slot needs at least q²/3. At q≥2401 and δ≥4 this exceeds 2q^(7/4)+3/2, a contradiction. If δ=1 or 3 and q is large, the 2-primary part was at most 16, so the odd part is a single primary factor of size at least q/16. Its fourth power, divided by at most 3, exceeds (5/3)q²+3/2 for q≥2401. The δ=2 branch is small already. This leaves only a finite range of all possible two-prime counterexamples, covered by the replay below.

## A small exact CRT replay

For each primary component p^a put D=p^(4a−1_(p=2 or 3)). Choose a slot r=0,1,2,3 and impose n≡−r mod D. Combine these by CRT. The complete modulus is at least q⁴/6, and a positive output index must satisfy 3(2n+3)<10q². For q≥4 the modulus exceeds this index bound, so each assignment leaves at most its least positive representative; at q=2,3 the same holds by checking the exact moduli 8,27. The zero residue is also out of range at its first positive representative. Partial CRT representatives are nondecreasing, permitting exact pruning. For each marked candidate test the full divisibility by q⁴ and binary-search the strictly increasing input product.


```js

function check(Q){
 const sp=new Uint32Array(Q+1);
 for(let p=2;p<=Q;p++)if(!sp[p])for(let j=p;j<=Q;j+=p)if(!sp[j])sp[j]=p;
 let marks=0,divs=0,solutions=[];
 const P=n=>n*(n+1n)*(n+2n)*(n+3n);
 const md=(x,m)=>(x%m+m)%m;
 function inv(x,y){let [a,b,s,t]=[x,y,1n,0n];while(b){let q=a/b;[a,b]=[b,a-q*b];[s,t]=[t,s-q*t];}return md(s,y);}
 for(let q=2;q<=Q;q++){
  let t=q, M=1n, ladder=[];
  while(t>1){let p=sp[t],j=1n;while(t%p===0){t/=p;j*=BigInt(p);}
   let d=j**4n/BigInt(p===2||p===3?p:1);ladder.push([d,inv(M%d,d),M]);M*=d;
  }
  const q2=BigInt(q)**2n,q4=q2*q2;
  function walk(i,x){
   if(3n*(2n*x+3n)>=10n*q2)return;
   if(i===ladder.length){
    if(x===0n)return;marks++;
    const f=P(x);if(f%q4!==0n)return;divs++;
    let a=0n,b=x;while(b-a>1n){let m=(a+b)/2n;if(q4*P(m)<=f)a=m;else b=m;}
    if(a&&P(a)*q4===f)solutions.push([q,Number(a),Number(x)]);return;
   }
   const [d,v,M]=ladder[i];
   for(let r=0n;r<4n;r++)walk(i+1,x+M*md((-r-x)*v,d));
  }
  walk(0,0n);
 }
 return {Q,marks,divs,solutions};
}
console.log(check(1000000));
```

The output is {Q:1000000, marks:8, divs:6, solutions:[]}; marks count slot assignments passing the bound. Thus the small range is exhausted, and outside it the proof excludes every q with only one or two primary factors. Higher-factor bases beyond the replay remain open. This is about a multiplicative relation among four-simplex numbers, not additive Pollock covering.
