# Vanishing order on minimum three-bit Lucas supports

Continue the [two-bit classification](https://github.com/eliottcassidy2000/math/blob/9cd5b4f50906b5a2046adfd2844be8e4dc23efb0/research/gilbreath-optimal-apex-stencil-two-bit-classification-and-nine-primes.md). Let the depth be d=a+b+c for increasing powers of two. A minimum-support stencil uses exactly the eight Lucas sites with odd integer coefficients, and its endpoints have absolute weight one. Its vanishing order at z=1 is **at most five for nonconsecutive bits**, and the sharp maximum for consecutive bits is **seven**. In the nonconsecutive case with an adjacent lower pair the sharp maximum is **four**. With an adjacent upper pair it is also **four**, except that the family (a,4a,8a) has sharp maximum **five**. With no adjacent pair the bracket is 3–5, subject to the further gcd veto below.

## Six and seven moments

Divide sites by a and write x=b/a and y=c/a. They are 0,1,x,x+1,y,y+1,x+y,x+y+1, symmetric about D/2 with D=1+x+y. The one-dimensional order-seven null vector V is the reciprocal Vandermonde vector. Normalize by V_0=1. At site 1,
```
|V_1| = (x+1)/(x−1) · (y+1)/(y−1) · (x+y+1)/(x+y−1).
```
The normalized symmetric order-six vector has U_j=(D−2j)V_j/D. Multiplication by a centered linear function consumes one moment and changes reflection parity, so this is the unique symmetric vector up to scale. The magnitude at site 1 simplifies to
```
|U_1| = (x+1)(y+1)/[(x−1)(y−1)].
```
For order at least six, the symmetric and antisymmetric sectors are each one-dimensional by splitting the Vandermonde conditions around the center. The endpoint magnitudes constrain the stencil to be either U or V. If x≥4 and y≥8, both magnitudes are strictly between 1 and 3 (the larger is bounded by (5/3)(9/7)(13/11)<3). If x=2 and y≥8 the magnitudes are 3+6/(y−1) and 3+12/(y−1), strictly between 3 and 5. These cannot be odd integers.

## Fifth-order exclusions

At order five the symmetric sector is still one-dimensional. If the endpoints have the same sign, the symmetric component must equal U. All its weights are integers, as they are averages of pairs of odd integers. For x≥4 the only possible integer magnitude at position 1 is 2, forcing (x−3)(y−3)=8, which has no solution here (x=4 would give y=11). For x=2 and y≥8 the magnitude lies strictly between 3 and 4. Thus in the nonconsecutive case an order-five vector has opposite endpoint signs and no symmetric component.

Write the lower-half coefficients as (1,A,B,C), at doubled centered distances (D,d1,d2,d3)=(y+x+1,y+x−1,y−x+1,y−x−1). Their first and third centered moments must vanish. If x=2, reduce the two equations modulo y−1: they force 4+2A−2C=0 and 64+8A−8C=0. Hence y−1 divides 48, impossible for powers y≥8. If y=2x, reduce modulo x−1: the same argument, with A+B in place of A−C, forces x−1 to divide 48, impossible for powers x≥8.

For a further exact veto, subtract flat coefficients (1,−1,−1,1), writing the last three changes as 2u,2v,2w. The two rows become
```
d1 u+d2 v+d3 w=0,
d1³u+d2³v+d3³w=−12xy.
```
Since gcd(d1,d2,d3)=1, the second row's values on the integral kernel of the first are the ideal of the 2×2 minors. Dividing all minors by 4 gives the exact integer solvability condition
```
gcd((x−1)y d1 d2, x(y−1)d1 d3, (y−x)d2 d3) divides 3xy.
```
This only qualifies the weight vector, not the sign-chamber realization. At (x,y)=(4,8), scale a=1, the equations give 77A+5B=−130 and require A an odd multiple of five. The path bound |A|≤13 leaves only (A,B,C)=(−5,51,−71) or (5,−103,149).

## Attainment

The [strict signed-block construction](https://github.com/eliottcassidy2000/math/blob/ffbf68affc6260cfb8bc971d3a575bd25d2b7c24/research/heraclitus_gilbreath_strict_apex_sharp_lucas_support_all_widths.md) builds these products while keeping the first two ordinary difference stages. For consecutive bits use (1−z^a)^7, with all eight binomial weights odd. For an adjacent lower pair and separated upper bit use (1−z^a)^3(1−z^c); for an adjacent upper pair use (1−z^a)(1−z^b)^3. The factors' supports give the eight distinct Lucas sites in each case. The degree is the depth, and the order-four bound is sharp in the families where the modular veto proves it. For all other triples the flat product over the three strides attains three.

## The exceptional family has order five

Both candidate weights at a=1 are realized. To find the sign chains, divide the target by z−1. The first quotient is forced because the starting tape is increasing. In each subsequent quotient choose signs preserving its coefficient magnitudes, require coefficient sum zero, and continue to the scalar 1. Reverse the recovered sign arrays by cumulative integration with a positive common shift at each row. This gives these explicit, independently checkable witnesses:

```js
const cases=[[[0,998,2667,3928,4893,5708,6621,7487,8187,9055,9922,10439,10440,10956],[1,-5,0,0,51,-71,0,0,71,-51,0,0,5,-1]],[[0,1729,3726,5636,7369,8836,10153,11471,12905,14066,14861,15291,15292,15694],[1,5,0,0,-103,149,0,0,-149,103,0,0,-5,-1]]];
for(const [x,w] of cases){
 let a=x.slice(), rows=[];
 while(a.length>1){const z=a.slice(1).map((u,i)=>u-a[i]);if(z.some(u=>!u))throw Error('tie');rows.push(z.map(Math.sign));a=z.map(Math.abs);}
 let v=[1];for(const s of rows.reverse()){const q=v.map((x,i)=>x*s[i]);v=[-q[0],...q.slice(0,-1).map((x,i)=>x-q[i+1]),q.at(-1)];}
 if(v.join()!==w.join()||a[0]!==1)throw Error('stencil');
 for(let k=0;k<=5;k++){const m=w.reduce((s,u,i)=>s+u*i**k,0);if((m===0)!==(k<5))throw Error('moment order');}
}
```

For a=2^r replace every signed unit-stride stage of either witness by a signed stride-a difference. The first two stages have product S₂(E^a−1)² (the original first-stage sign is positive), so form that pair using the two ordinary initial stages and the subsequent dyadic plus factors. All remaining stride-a stages can append their chosen sign arrays. Specify the original witness's signs on the multiples-of-a sublattice and pick arbitrary signs on the others; the apex only depends on that sublattice, and backward positive integration realizes the full schedule. The resulting stencil is W(z^a) and retains order five.

This is an index-stencil theorem in strict formal chambers, not a statement that prime blocks attain all these chambers or a prime-2 wall bound.
