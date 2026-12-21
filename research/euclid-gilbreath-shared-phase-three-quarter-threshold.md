# The shared Gilbreath wheel has a sharp 3/4 threshold

Fix one dilation and one starting residue at each wheel prime for all input tapes of the [balanced inner-product gadget](erdos-gilbreath-one-bit-apex-inner-product-budget.md). Let W_n(alpha) be the smallest dilation for which at least an alpha fraction of the 4^n tapes survive those common phases. The public wheel is a coherent collection of residues, equivalently every finite subset can be prescribed by CRT. It is not a claim of one absolute starting prime realizing multiple tapes.

For fixed alpha:
 
    alpha > 3/4:             log W_n(alpha) = (145/12 + o(1)) n,
    9/16 < alpha <= 3/4:     log W_n(alpha) = (95/8 + o(1)) n.

Compare the much smaller [individual-phase rate](euclid-gilbreath-random-individual-wheel-core-exponent.md) 1867/504. A different starting residue for each tape is not a small change.

## A product rule on the actual packet variables

For each prime not dividing the dilation, the fixed starting residue forbids one offset residue (p=2 just fixes starting parity). If a deterministic padding or anchor hits that residue no tape survives. Otherwise collect a forbidden type set F_j in each packet, uniting restrictions across all wheel primes. A packet has four choices, so the legal fraction is exactly the product of (1−|F_j|/4). Every omitted prime whose full union covers the wheel forces some nonempty F_j. Hence above 3/4 not even one such prime can be omitted; this gives the first line by the [union wheel exponent](euclid-gilbreath-wheel-exponential-rate.md). Above 9/16 at most one packet is restricted, and at most one type can be forbidden in that packet, since two restrictions cost at least (3/4)^2 and two forbidden types in one packet leave only half. Fix this packet j, and choose y=j/n.

## Which primes could be omitted by forbidding just one type?

The offsets within a packet that occur in exactly one type are 6 in 10 and 7,12 in 01. Thus for p>30 an omitted prime must have a chosen residue represented by exactly one site in the *full union*: a rare offset o from packet j. Every other site congruent to it would force another forbidden type or another packet. For p≤n with p coprime to 30 the deterministic packet anchors cover, so consider p>n. Put t=p/n. As before, let b=p mod30, let t_o=−o b^(-1) mod 30, and let lane length w_z be 4/3 for the twelve padded lanes and 1 otherwise. The residue from o is unique modulo p exactly when the scaled ordinate 30y is outside the other lane intervals

    [(t_z−t_o+30h)t, (t_z−t_o+30h)t + 30 w_z]

up to O(1/n) shifts, with arbitrary integer wraps h. One may bound h by −2 through 2. It suffices to examine t between 1 and the full-union cutoff in its class. All rare offsets are unpadded, so there is no ambiguity from another copy of the same lane when t>1.

Sweeping the linear interval endpoints gives only these nonempty open regions (always 40/3<t<15):

    prime class    rare offset    allowed ordinate 30y
        11               6         40−2t < 30y < t
        11               7         40−t  < 30y < 2t
        19               6         40−t  < 30y < 2t
        19               7         40−2t < 30y < t

There is no open region for offset 12. In particular each fixed type and location can save primes in **at most one** of these two classes, because the two ordinate bands for that offset are disjoint (y between 1/3 and 1/2, or y between 5/6 and 1). Boundary effects change the t cutoffs by O(1/n), uniformly in the packet j. To see this without neglecting discrete boundary points, all genuine crossings of distinct lane endpoints have one of finitely many fixed t values. Outside constant-width p bands around them, intervals from distinct lanes overlap strictly by more than the rounding allowance whenever their limit overlaps. The only remaining boundaries compare 30y to affine endpoint functions of nonzero slope (different lanes); their rounding moves their p thresholds by O(1). Thus only O(log n) logarithmic cost has been ignored.

The maximum possible saving in log W is (15−40/3)n/8+o(n)=5n/24+o(n). It is attained by taking j=floor(8n/9), forbidding type 01, and for primes 11 mod 30 from (40/3)n+O(1) to 15n−O(1) selecting the residue of offset 7 in that packet. Include every other union-forced wheel prime in the dilation. Choose a missing union residue for all other primes. Then exactly three quarters of all tapes survive. Subtract 5/24 from 145/12 to obtain 95/8.

## Reproduce the finite open-region table

```js
const D=[1,7,11,13,17,19,23,29], C=[40/3,10,15,10,10,15,10,40/3];
const O=[0,1,3,5,6,7,8,10,11,12,13,15,16,18,20,21,23,25,28];
const L=new Set([0,3,5,8,10,13,15,18,20,23,25,28]);
const mod=x=>(x%30+30)%30;
for(let i=0;i<8;i++)for(const o of [6,7,12]){
  const inv=D.find(v=>mod(v*D[i])===1), s=z=>mod(-z*inv);
  const I=O.filter(z=>z!==o).flatMap(z=>[-2,-1,0,1,2].map(h=>
    [s(z)-s(o)+30*h,L.has(z)?40:30]));
  const E=[[0,0],[0,30],...I.flatMap(([a,b])=>[[a,0],[a,b]])];
  // Breakpoints are rationals of denominators at most 150. Use
  // a small tolerance only to coalesce equal floating representations.
  const roots=[1,C[i]];
  for(const [a,b] of E)for(const [c,d] of E)if(a!==c){
    const t=(d-b)/(a-c);
    if(t>1+1e-9&&t<C[i]-1e-9&&!roots.some(x=>Math.abs(x-t)<1e-9))roots.push(t);
  }
  roots.sort((a,b)=>a-b);const pieces=[];
  for(let j=0;j+1<roots.length;j++){
    const lo=roots[j],hi=roots[j+1],t=(lo+hi)/2;
    const A=[...E].sort(([a,b],[c,d])=>(a-c)*t+b-d);
    for(let k=0;k+1<A.length;k++){
      const [a,b]=A[k],[c,d]=A[k+1],y=((a+c)*t+b+d)/2;
      if(y<=1e-8||y>=30-1e-8||c*t+d-(a*t+b)<=1e-8||
         I.some(([p,q])=>p*t<y&&y<p*t+q))continue;
      const pair=[a,b,c,d].join(",");
      if(pieces.length&&pieces.at(-1)[1]===lo&&pieces.at(-1)[2]===pair)
        pieces.at(-1)[1]=hi;
      else pieces.push([lo,hi,pair]);
    }
  }
  if(pieces.length)console.log(D[i],o,pieces);
}
```

The calculation is exact with rational endpoints and interior mediants; the short replay uses dyadic floating evaluation only to report the open pieces. This is a restricted modular reduction boundary. It does not certify consecutive-prime adjacency or the Gilbreath conjecture.
