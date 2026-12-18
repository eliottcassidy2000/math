# Graded reflection at the Erdős 361 boundary detects Smith data that determinants miss

Two separate inputs. [Zhuang–Li–Cai–Yang, Proposition 4.1](https://arxiv.org/pdf/2612.28414v1#page=13) reflect the central interval about the prescribed sum after passing to the repeated-sum problem. A chosen lower core generates a monoid; the lower member of a reflection pair is used if already generated, and the upper member is used otherwise. [The Lichtenbaum preprint, Proposition 3.9 and Corollary 7.14](https://hexagonmath.org/pdf/2612.03275v1#page=27) compare two determinant expressions at finite p-adic precision by matching their valuation at a specialization; its separate sharp p=2 case is on p. 45. This note implements the first move with finite grades and tests exactly what the second kind of scalar read cannot determine. It does not verify or rely on the Lichtenbaum preprint's main theorem.

## Exact finite reflection identity, including weighted banks

Let G be a finite abelian group. Let R(n,m;ν) maximize the size of a bank in {1,…,m}×G whose additive monoid avoids (n,ν); terms may repeat. For floor(n/2)≤m<n, put a=n−m and
    κ = 0                           if n is odd,
        #{g in G : 2g=ν}             if n is even.
Then
    R(n,m;ν) = R(n,a−1;ν) + ((2m−n+1)|G|−κ)/2.
For a nonnegative weighted bank with equal weights on opposite points of the band, use the optimal weighted core and replace the additive term by one weight per non-fixed reflection orbit. No symmetry of weights below the band is necessary.

Indeed the map (t,g)↦(n−t,ν−g) is an involution on [a,m]×G (empty band allowed). At most one member of any two-cycle is allowed; fixed members are forbidden since the same term may be added twice. In the reverse direction fix an optimal core below a and let Λ denote its repeated-sum monoid. For every orbit of two different time coordinates, include its lower point if it is already in Λ and otherwise its upper point. All selected points strictly below n/2 are therefore in Λ. An upper point cannot participate in a target sum: all the other points must have time strictly below n/2, and the reflected lower point was chosen specifically to lie outside Λ.

When n is even, consider each two-cycle on time n/2. The two points cannot both be in Λ, or Λ would hit the target. If exactly one is in Λ, select it; if neither is, select either. Any single selected midpoint has its reflection outside Λ. Two selected midpoints cannot hit the target because they are not a reflection pair and no fixed point is selected. This checks every possible representation. The number of free midpoint choices in this particular completion scheme is exactly two to the number of midpoint two-cycles with both points outside Λ.

The reflection proof works over the entire marked grade group without projecting away the target. It proves an exact repeated-sum transfer, not an asymptotic distinct-sum theorem in several grades, a claim about prime detection, or Pollock coverage. At n=2,m=1 the exact distinct-sum optimum is instead (|G|+κ)/2: one can take every fixed point itself because it cannot be used twice. The exact discrepancy between the models there is κ.

## The scalar-determinant control

When ν belongs to 2G, κ is |G[2]|; otherwise κ=0. Thus for even n the geometry of the middle layer requires both the marked class in G/2G and the rank of the binary torsion, not just the total index. The smallest transparent comparison is
    diag(1,4): cokernel C4,     |G[2]|=2;
    diag(2,2): cokernel C2²,    |G[2]|=4.
At n=2,m=1,ν=0 their repeated capacities are respectively 1 and 0, despite identical determinants over the integers, hence at every finite precision. The binary kernels of the presentations distinguish them. This is not an objection to scalar valuation recovery in Proposition 3.9; it identifies additional information needed for this different, marked observable.

For the torsion grade of the [Petersen crossing-to-repair Smith register](https://github.com/eliottcassidy2000/abstract-structures/blob/951e3306b491a6a3c03487b70bf6ba5c7f1a8f4c/abstract-concepts/petersen-crossing-repair-signed-integral-cover-obstruction.md), take G=C2⁵⊕C4 (the finite torsion in the saturated image, not the free cokernel). Here |G|=128, |2G|=2, and |G[2]|=64. At even n the seam contributes 32 fewer slots for the two marks in 2G than for the other 126 marks. In a pure middle layer the repeated capacities are 32 and 64, respectively; the distinct capacities are 96 and 64. This is an actual transfer through the Smith grade group, not a claim that Petersen repairs themselves form the additive bank.

## Replay

Exhausting 2,720,746 small banks (209 marked parameter cases) checks the formula for the trivial group, C2, C3, C4 and C2², and checks the distinct-vs-repeated discrepancy in the isolated middle layer.

```js
const groups=[
 {name:"trivial",g:1,plus:()=>0},
 {name:"C2",g:2,plus:(a,b)=>a^b},
 {name:"C3",g:3,plus:(a,b)=>(a+b)%3},
 {name:"C4",g:4,plus:(a,b)=>(a+b)%4},
 {name:"C2xC2",g:4,plus:(a,b)=>a^b},
];
let cases=0,banks=0;
for(const {name,g,plus} of groups){
 function solve(n,m,nu,repeat){
  let best=0;
  for(let mask=0;mask<2**(g*m);mask++){
   const A=new Uint8Array((n+1)*g);A[0]=1;let k=0;
   for(let i=0;i<g*m;i++)if(mask>>i&1){
    const t=1+(i/g|0),b=i%g;k++;
    for(let s=repeat?t:n;s>=0&&s<=n;s+=repeat?1:-1){
     const from=repeat?s-t:s, to=repeat?s:s+t;if(to>n)continue;
     for(let a=0;a<g;a++)if(A[from*g+a])A[to*g+plus(a,b)]=1;
    }
   }
   if(!A[n*g+nu])best=Math.max(best,k);
   banks++;
  }
  return best;
 }
 for(let n=2;n<=8;n++)for(let m=Math.floor(n/2);m<n&&g*m<=16;m++)
 for(let nu=0;nu<g;nu++){
  const fixed=n%2===0?Array.from({length:g},(_,a)=>a).filter(a=>plus(a,a)===nu).length:0;
  const start=n-m;
  const expected=solve(n,start-1,nu,true)+((2*m-n+1)*g-fixed)/2;
  if(solve(n,m,nu,true)!==expected)throw Error([name,n,m,nu,expected]);
  if(n===2&&m===1&&solve(n,m,nu,false)-expected!==fixed)throw Error("distinct");
  cases++;
 }
}
console.log({cases,banks});
```
