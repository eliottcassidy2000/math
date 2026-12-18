# A single reflected three-pair star cannot give four consecutive fixed-moment totals

The [two-center obstruction](https://github.com/eliottcassidy2000/math/blob/84c5b4544d401832798d568b17c608adc6c45d01/research/pollock-two-reflection-centres-cannot-fill-cubic-interval.md) treats two freely varying centers of paired slots. If the second center carries only the leftover singleton, the restriction is much stronger. At fixed first and second index moments, a single star of three reflected pairs plus one singleton has **at most three consecutive tetrahedral totals**. This holds for integer or half-integer pair centers, with or without distinctness. Three are attained allowing repeats. On the compatible step-four progression for octahedral totals the same cutoff holds.

The number of distinct, not necessarily consecutive, totals is O(S) at fixed index sum S. The linear order is sharp even with seven positive distinct indices. Thus local three-square solvability can produce many valid seven-term decompositions without making this fixed-moment chart capable of filling a long interval.

## One signed center coordinate determines the whole value

Write F(x)=(x³−x)/6, let A=S/7, K=(Q−7A²)/2, and let the center of all three pairs be A−j. The singleton is forced to be A+6j. The three pair offsets u,v,w satisfy u²+v²+w²=K−21j². Expansion yields

    J = 7F(A) + AK + 56j³ − Kj.

So the individual square choices affect realizability and collisions but not the cubic total. As the pair center varies, j changes in half-unit increments on one fixed coset, with only O(S) possibilities. For octahedral O(x)=4F(x)+x the same readout is multiplied by four and shifted by S.

To see the stronger consecutive cutoff, use an integer parameter for the half-unit steps; the cubic then has absolute leading coefficient 7. If L≥4 consecutive totals were represented, pick one center parameter per total, sort these L distinct integers, and take four at ranks 0,h,2h,3h, where h=floor((L−1)/3). They are separated by at least h, and all four values lie in the interval of width L−1. Subtract its midpoint and compute their third divided difference. The sum of the four reciprocal denominator bounds is 4/(3h³), so the absolute leading coefficient is at most 2(L−1)/(3h³). This would imply L−1≥(21/2)h³, impossible since L−1≤3h+2 for h≥1. This argument does not assume the polynomial is monotone.

For exact attainment with repeats take integer A≥10, K=57 and j=−1,0,1. At ±1, the offset squares are 4,16,16, summing to 36; at zero take 16,16,25. The totals are the central value and its two neighbors. With distinct indices a two-consecutive witness is K=391, j=1,2: use offsets (1,12,15) and (1,9,15), respectively. This note leaves open whether three consecutive are possible with all seven indices distinct in this restricted chart.

## Linear many distinct outputs, with an elementary collision exclusion

For large integer A choose K within 200 below A²/3 with K≡155 mod 200. Let j run over multiples of 20 between A/10 and A/9. Then K−21j² is positive, ≡3 mod 8 and ≡5 mod 25. The three-square theorem supplies offsets; the first congruence makes all three odd, hence nonzero. If two absolute values agreed, the equation would have the form 2x²+y²≡5 mod 25. Modulo five, −2 is a nonsquare, so both variables would be divisible by five, a contradiction modulo 25. Thus their absolute values are distinct. Their size is less than √K, so all reflected indices are positive and the singleton is beyond every reflected index because 7j>√K. The derivative of 56j³−Kj is positive on this interval. These ≫A different j therefore give ≫A distinct valid totals.

This is an obstruction to collapsing the cubic Pollock construction to one freely positioned ternary star. It does not obstruct an unpaired seven-term representation, a second nontrivial star, or an algorithm that changes the first two moments on every target. For the graph analogy, this is exactly what a vertex port with no independent branch variance cannot restore; it is not a proof of Pollock or a consequence of Kintali's drawing conjecture.

## Replay

```js

const mod=(a,m)=>(a%m+m)%m,F=x=>(x*x*x-x)/6;
let checked=0;
for(const A of [1800,2500,3600,5000,8000,12000,16000,20000,24000,30000,40000,50000,60000,80000,100000]){
 const K=Math.floor(A*A/3)-mod(Math.floor(A*A/3)-155,200);
 let last=-Infinity;
 for(let j=20*Math.ceil(A/200);9*j<=A;j+=20){
   const V=K-21*j*j;
   let good;
   for(let x=1;x*x<V&&!good;x+=2)for(let y=x+2;x*x+2*y*y<V;y+=2){
     let z=Math.floor(Math.sqrt(V-x*x-y*y));
     if(z>y&&z*z===V-x*x-y*y){good=[x,y,z];break;}
   }
   if(!good)throw Error([A,j,V]);
   const U=good.flatMap(w=>[A-j-w,A-j+w]).concat(A+6*j);
   const J=U.reduce((s,u)=>s+F(u),0);
   if(U.some(x=>x<2)||new Set(U).size!==7||U.reduce((s,x)=>s+x,0)!==7*A||
      U.reduce((s,x)=>s+x*x,0)!==7*A*A+2*K||
      J!==7*F(A)+A*K+56*j**3-K*j||J<=last)throw Error([A,j,U,J]);
   last=J;checked++;
 }
}
if(checked!==259)throw Error("count");
console.log(checked);
```
