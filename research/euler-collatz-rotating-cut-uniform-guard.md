# A uniform analytic guard for Levchenko's rotating cuts

[Levchenko's paper, §§2–4](https://github.com/pml777/collatz-cycle-bound/blob/main/paper/grid_bound.tex) reports at least 1,643,749,725,074 odd terms in any nontrivial positive cycle, using the published verification below 2^71 and a finite crossing sweep. I checked the telescope and replayed the displayed large crossing: 122 bits at step 84, first below the floor at step 273, at 2140833548257084332313. I did not reproduce the third sweep. The Lean deduction takes the finite tests as hypotheses.

The upper-level guard (Test 1) can be verified for the actual integer cuts **without scanning any pieces**. This separates the uniform carry margin from the finite descent witnesses. With the paper's symbols, let B_j*=F·3^(j/q) and ε=log 2−(h/q)log 3. For each of the three rows,

    |b_j−B_j*| < 2^39     for every 0≤j<q.

Here is a rounded-arithmetic certificate for that assertion. Put α=3^(1/q), δ=α−1, and C=2^240. The three printed seeds satisfy |p_0/C−α|<2^−210; also 0<δ<2^−37. The short BigInt check below verifies these and the final margin. Relative errors in p_i/C vs α^(2^i) obey e_(i+1)≤3e_i+1/C as long as e_i<1. Up to i=41 that gives e_i<2^−143 (use 3^41<2^65 and the geometric sum; in fact 3^41<2^65 exactly). The rounded block-start product has at most 42 factors, each with that relative error, and each floor contributes relative perturbation at most 1/C when normalized by the *exact* prefix, which is ≥1. The relative error in M/C at block start is <2^−136, by the same error propagation, multiplying now by factors within 2^−143 of the exact normalized multiplier. Repeated multiplication by p_0/C−1 up to three times adds <4·2^−210+4/C of absolute error against 3^(d/q) δ^i (all exact intermediate magnitudes ≤3). The block-start absolute error is at most 3·2^−136 and is not amplified by the multipliers, which lie in (0,1). Multiplying by F=2^125 and flooring gives |A_i−F·3^(d/q)δ^i|<2 for i=0,1,2,3. At u<8192 the total coefficient error is <2Σ_(i≤3) binom(u,i) <2^38. The binomial tail beginning at degree four is bounded by 3F (uδ)^4/[24(1−uδ)] <2^30, since uδ<2^−24. These give the claimed 2^39 bound.

The band follows separately. Seeds and their rounded powers are at least C; the block-start product is therefore ≥C, and A_0≥F, with other coefficients nonnegative. The top real cut is at least 3F(1−exp(−log(3)/q)) below 3F, more than F/q>2^83 since log 3>1, q<2^42, and 1−exp(−1/q)>1/(2q). Hence the error still leaves b_j<3F.

Divide the actual guard by g: its left side before scaling by 3^K is 2b_r/g−b_j. The error is at most 3·2^39, since g≥1. The ideal guard is at least F ε, using exp(ε)−1≥ε. Consequently it suffices that

    4D·3^K ε > 1 + 3^(K+1)·2^39/W.

The following integer check verifies this, using log series with fixed-point lower and upper bounds and a short exponential polynomial. It covers only the uniform guard, not Test 2.

```js
const rows = [
[217976794617n,137528045312n,3n,1766847064787289313716944447676628225080522413450415828570008717337444372n],
[1411629234715n,890638885193n,5n,1766847064779759393126774879283610802103658955537308274307072049129123079n],
[2605281674813n,1643749725074n,6n,1766847064779129385258593127786162938468751752412763220316174582181123168n]
];
const S=1n<<280n;
function log(d) {
  let p=d,l=0n;
  for(let i=0;i<140;i++){l+=2n*S/(BigInt(2*i+1)*p);p*=d*d}
  return [l,l+512n]; // 140 floors + geometric tail < 512 units
}
const [l2]=log(3n),[l3,u3]=log(2n);
const fac=[1n,1n,2n,6n,24n,120n,720n];
function pol(x){
  let v=S;
  for(let i=1;i<=6;i++)v+=x**BigInt(i)/(fac[i]*S**BigInt(i-1));
  return v;
}
for(const [q,h,K,p] of rows){
  const lo=pol(l3/q), y=(u3+q-1n)/q;
  if(y >= (1n<<243n)) throw Error("argument ≥ 2^-37");
  const hi=pol(y)+10n+(1n<<22n); // floors + geometric bound for exp tail
  if(hi-S >= (1n<<243n)) throw Error("delta");
  if((p<<40n)<=hi-(1n<<70n) || (p<<40n)>=lo+(1n<<70n))throw Error("seed");
  const m=(1n<<73n)*3n**K*(q*l2-h*u3);
  const gap=(3n**(K+1n)*q*S)>>13n;
  if(m<=q*S+gap)throw Error("margin");
}
```

The main structural link to the previous signed-table first-hit work is that a repeated residue or band index is not an actual crossing: the orbit test still needs the integer state. Here the analytic estimate eliminates the *entire high-level guard ledger*. The genuine crossings in the finitely many low levels still need their own descent receipts. The inequality constrains odd density in non-descending segments, but it does not rule out divergent orbits or prove Collatz.
