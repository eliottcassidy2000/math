# The last live Pell spill has one exact reversal residue class

[Euler's sharp all-depth cutoff](./pell-collatz-signed-order-sharp-tail-at-every-depth.md) proves that after h further synchronized odd updates, the last odd-J minus spill that can reverse the order is k=2h, meaning a=2h+3 halvings at the first minus exit. It exhibited one subcylinder. The **entire eventual reversal set in that extremal spill class** is one explicit dyadic cylinder, and its conditional density is exactly 2^(−B_h).

Start from x₀=2^(2h)y+1 on plus and y on minus, with y odd and distributed by the exact Pell-address pushforward. Evaluate the h-step odd-only minus map at the negative rational 2-adic point β=−1/3^h. Let B_h be its total halving exponent there. Then
     
    x_h < y_h eventually along a fixed address
    iff y ≡ −3^(−h) mod 2^(B_h+1).

More concretely no input outside that cylinder reverses, and all sufficiently large positive inputs in the cylinder do. The contribution to the **unconditional** Pell-index density from this last odd-J spill class is (1/3)·2^(2−2h−B_h). This prices only the last live class, not the sum over earlier spills and even J.

## The symmetric last-gate comparison

As in the sharp cutoff proof, plus has h−1 forced exponent-two steps, followed by the odd part of 3^h y+1. Write e=v₂(3^h y+1). On the actual minus word of total B(y), the output is (3^h y−C)/2^B(y) with C>0 constant on that word. If e≤B(y), plus is larger for every positive y with those words: even at equal total valuations the plus numerator is larger.

Now an h-step accelerated odd word of total valuation B selects a residue cylinder modulo 2^(B+1) on its odd input. This follows by lifting the input by 2^(B+1): throughout the chosen trajectory, each gate's numerator changes by a multiple of the next higher power than its exact valuation, so the word persists. Consequently if e>B_h, the two inputs y and β agree mod 2^(B_h+1) and B(y)=B_h. Conversely if e>B(y), they agree mod 2^(B(y)+1), so the word evaluated at β is that same minus word and again B(y)=B_h. Thus the strict-slope reversal condition is exactly e>B_h. This argument excludes all other cylinders, even ones whose minus sum differs.

There is also a uniform finite-exception bound within the winning class. There the minus numerator correction is one fixed C and e≥B_h+1, so for 3^h y>2C+1 the plus output is smaller than the minus output simultaneously for every allowed e. The finite small-height exceptions have zero Pell density. The winning congruence is one odd class modulo 2^(B_h+1), giving the claimed fraction. Inside it, e−(B_h+1) has the ordinary geometric distribution, so the limiting ratio of the two outputs along the refined exponent class is 2^(B_h−e).

## An integer compiler for the rational test address

Start c=1. For j=h−1,h−2,...,0, add 3^j to c, record its 2-adic valuation b_j, and divide by 2^b_j to make c odd. Then B_h=Σ b_j. This follows by negating the minus map and starting an odd-only plus iteration at 1/3^h; after i steps remove the guaranteed factor 3^i from its numerator over denominator 3^h. In particular the final integer c satisfies C+1=2^B_h c. The first eight values of B_h are 1,3,5,9,9,11,15,15, so the conditional densities are 1/2,1/8,1/32,1/512,1/512,1/2048,1/32768,1/32768. The first three match the extremal columns in the earlier second-, third-, and fourth-read calculations. Since B_h≥h, the unconditional last-class contribution is at most (4/3)·2^(−3h), even though a genuine positive reversal survives there for every h.

\`\`\`js
function B(h) {
 let c=1n, total=0;
 for(let j=h-1;j>=0;j--){
   c+=3n**BigInt(j);
   while(!(c&1n)){c>>=1n;total++;}
 }
 return total;
}
if(Array.from({length:8},(_,i)=>B(i+1)).join()!=="1,3,5,9,9,11,15,15")throw Error("compiler");
\`\`\`

The [adjacent-rung compatibility gate](./pell-collatz-adjacent-rungs-joint-continuation-gate.md) compares transported address cylinders, the [common Collatz landing-height bound](./chord-collatz-low-landing-height-time-barrier.md) constrains a different pair comparison, and the [critical Laurent endpoint correction](./exponential-integral-many-poles-exact-critical-boundary.md) gives an independent example of resolving a boundary by the actual marked constant rather than by a generic rank. This note gives neither a total reversal law at all depths nor a Collatz convergence proof.
