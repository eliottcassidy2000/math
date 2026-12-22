# An equal-clock Collatz seam invisible to six low carry bits

[Principia's stationary inverse-fiber frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md#stationary-inverse-fiber-extinction) is a read-only research source. [Lagrange's first invisible seam](https://github.com/eliottcassidy2000/math/blob/a5c26240debef1eacda4288f4e5bf4d16f143cfb/research/lagrange-collatz-virtual-clock-and-first-invisible-ferrers-seam.md) shows that the clock can agree with the physical first halving count while the two named states differ by four. That obstruction now survives six low bits.

For endpoint 198805, the least depth-11 odd 3-free predecessor is 18828395, with 24 halvings, and its first odd step reaches **28242593** using one halving. The least depth-10 predecessor is instead **28242529**, with 23 halvings. The budget difference is exactly the physical first halving count, but the states differ by **64**. Both their complete clock reading and their residues modulo 64 agree. This is an actual finite pair with a common endpoint, not a statement about a hypothetical divergent chain.

## Affine dynamic program

For each odd endpoint residue y prime to 3 modulo 3^(h+1), keep a pair (E,C) for the least predecessor, where the affine expression is (2^E y−C)/3^h. For sufficiently large y in a fixed residue, minimizing the predecessor is lexicographic in (E,−C). A uniform inverse word of budget ≤4h exists, by choosing one of the first two positive exponents of the correct parity that does not create a multiple of three. Thus only budgets ≤4h need be searched. This ordering is also valid for the explicit endpoint above: every inverse step on positive integers is at least (2y−1)/3, so all intermediate states through depth 11 there are above 2,000. For any competing path the product correction is consequently <(1+1/6000)^11<2, and higher E cannot produce a smaller start. The same argument holds for every y≥3^(h+1).

For the last backwards exponent a, form y'=(2^a y−1)/3 modulo 3^h; the condition that the inverse exists and is 3-free is 2^a y=1 mod 3 but not mod 9. If the chosen entry at y' is (E',C'), the candidate is (E'+a, 2^E'+3C'). Also retain the *first forward* a from that entry. Write it as k. On comparing depth h with h−1, a zero-charge seam has E_h=E_(h−1)+k and exact nonnegative jump
```
Δ = [C_(h−1) − (C_h−3^(h−1))/2^k]/3^(h−1).
```
The slope cancels because the halving budgets agree. Starting from the physical first edge and the depth-(h−1) minimum proves that Δ is a nonnegative even integer. A 3-adic unit residue has exactly one odd lift modulo twice the modulus, so there is no additional parity factor in the count.

| depth | positive zero-charge seams | largest jump | largest v₂ of a positive jump |
|---:|---:|---:|---:|
|5|4|4|2|
|6|24|10|2|
|7|88|10|2|
|8|356|24|4|
|9|1516|48|4|
|10|5448|52|4|
|11|19060|64|6|
|12|64206|138|6|

The exact replay evaluates every 3-adic unit in the indicated residue period, not a random sample. It detects the first failure of a four-bit carry mark at depth 8 and of a six-bit mark at depth 11. It does **not** establish that every fixed modulus ultimately fails, or that the virtual chain is physically realizable.

## Three old mechanisms that changed this test

1. [S245's converse cancellation](https://github.com/eliottcassidy2000/math/blob/d6c3e077145f8f31cc540d59bd4bda6d1fb54dd1/01-canon/theorems/THM-5117-physical-cut-switches-reversal-cancellation-and-primitive-sparse-cubes.md) preserves selected interface coordinates but changes a physical tournament count. It suggests separating eliminated slope from the surviving affine intercept here.
2. [S217's commuting Q/Z counters](https://github.com/eliottcassidy2000/math/blob/d6c3e077145f8f31cc540d59bd4bda6d1fb54dd1/05-knowledge/results/session217_exact_inverse_and_gate_limits_20261107/README.md#1-qz-words-are-two-counters-with-a-sharp-logarithmic-square-spectrum) distinguish clock information from what a realized graph carrier can cover. This is not a claimed commutation of Collatz steps; it motivates comparing different ordered words in one budget class.
3. [S258's directed-cut endpoint obstruction](https://github.com/eliottcassidy2000/math/blob/d6c3e077145f8f31cc540d59bd4bda6d1fb54dd1/05-knowledge/results/session258_endpoint_seed_20261111/SYNTHESIS.md#2-endpoint-constraints-become-a-positive-cut-not-an-integer-ideal) keeps a legal endpoint placement after the scalar gcd test passes. Likewise the affine budget plus residue here cannot replace the named intermediate state.

A sharper next gate is to prove a uniform bound on v₂(Δ), or construct zero-charge seams with v₂(Δ)→∞. Increasing only the absolute jump is not sufficient to prove that the dyadic mark fails.

## Exact replay

```js
const levels=[null];
for(let h=1;h<=12;h++){
 const mod=3**(h+1), prev=mod/3, A=new Uint8Array(mod),F=new Float64Array(mod), W=new Uint8Array(mod),G=new Float64Array(mod);
 let prevTab=levels[h-1], zc=0, max=0, vmax=0, hist={},wh=[];
 for(let y=1;y<mod;y++)if(y%3){
   let ba=100,bc=0,bw=0,bp=0;
   for(let a=y%3===1?2:1;a<=4*h;a+=2){
     if(a+h-1>ba)break;
     let yy=((2**a%mod)*y)%mod;
     if(yy%9===1)continue;
     yy=(yy-1)/3;
     let g=h===1?0:prevTab.A[yy], f=h===1?0:prevTab.F[yy];
     let k=a+g,c=2**g+3*f;
     if(k<ba||(k===ba&&c>bc)){ba=k;bc=c;bw=h===1?a:prevTab.W[yy];bp=a;}
   }
   A[y]=ba;F[y]=bc;W[y]=bw;
   if(h>=2){
      let e=prevTab.A[y%prev], f=prevTab.F[y%prev];
      if(ba===e+bw){
        let u=(bc-3**(h-1))/2**bw, delta=(f-u)/3**(h-1);
        if(!Number.isInteger(delta)||delta<0)throw Error([h,y,delta]);
        if(delta){zc++;max=Math.max(max,delta);let v=0,q=delta;while(q%2===0){v++;q/=2;}if(v>=vmax){if(v>vmax)wh=[];wh.push([y,delta,ba,bw]);vmax=v;}hist[delta]=(hist[delta]??0)+1;}
      }
   }
 }
 levels.push({A,F,W});
 const row={h,zc,max,vmax,hist,wh:wh.slice(0,8)}; console.log(row);
 if(h+1<=12)levels[h-1]=null;
}
```
