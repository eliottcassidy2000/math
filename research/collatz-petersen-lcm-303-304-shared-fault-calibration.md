# Shared fault calibration fits the 303/304-wrap LCM square

Use the four placements from the [303/304 window search](https://github.com/eliottcassidy2000/math/blob/7b777b12d3fcc8fa184392af5d7b91fe6fd281ce/research/collatz-petersen-lcm-square-303-304-and-baseline-rank.md). Their algebraic ranks fall to eight on plus and nine on minus, but **each of their ten coefficient scales has a distinct reference signature**, and also a distinct intact primary signature. For the reference the bit at edge e and coefficient a is floor(L_e/a) mod 2. For intact primary, toggle endpoints on plus (the intact order is the upper rival there); minus is unchanged.

The nine thresholds fit *inside the very same square* with distinct cells: all ten coefficients lie in (0,2 min(a)), and between consecutive rival pairs the product interval has width Theta(M), with both rivals on either side reading the same zero or one quotient. Products z² of diagonal cells have O(sqrt(M)) separation in these intervals. All these products are O(M) with coefficient at most 309, whereas the square's potential product is asymptotic to Y M and Y>89,000. The threshold cells thus fit once the board is sufficiently large, and avoid the fifteen primary cells, whose slope coefficients all exceed 309.

For all four placements the noisy threshold-only budgets therefore remain 7 and 10 for one and two faulty threshold reports, by the [full ten-rank comparison replay](https://github.com/eliottcassidy2000/math/blob/6e7db483ebd78de1f44f917cdfd4891f6730ff77/research/collatz-petersen-shared-threshold-calibration.md). Hence the 303/304 construction gives **22 cells total at one fault and 25 at two**, producing a calibrated edge word with at most the number of physical faults. It does not make that edge word a two-error-correcting code: a Petersen star has weight three. This is not fifteen cells with a *known* raw baseline, nor an optimality claim among arbitrary mixed queries.

To replay the signature test, insert this at the search's `count++` leaf immediately after computing `A,Q`:

```js
for (const intact of [false,true]) {
  const words = A.map((a,i)=>Q.reduce((w,L,j)=>{
    const bit = (Math.floor(L/a)&1) ^ Number(intact && start===297 && E[j].includes(i));
    return w | (bit<<j);
  },0));
  if (new Set(words).size!==10) throw Error("collapsed calibration signature");
}
```
