# The last three length-76 Pell tapes need only a 35-phase shared clock

This replays the two published seven-prime banks for the terminal landing-4 length-76 tapes. It does not extend the third-join cutoff or prove universal descent. Source tape coefficients, initial phase equations, and bank minima: [length-76 bank replay](https://github.com/eliottcassidy2000/math/blob/e7398f1c57b56410ccda2b02295438e894180a14/research/collatz-length76-three-terminal-tapes-sharp-seven-prime-bank.md). The tree method is [Euler's shared-clock join tree](https://github.com/eliottcassidy2000/math/blob/7241d43aad40a0f5bd478b2cb872adf07ddfec71/research/collatz-pell-shared-clock-join-tree-and-triangle.md).

## Exact tree test

On a conditioned branch e=r+Mz, a period D becomes a valid period k=D/gcd(D,M) for z. Make one node per read of period k_i and weight the edge ij by Ω(gcd(k_i,k_j)), where Ω counts prime factors with multiplicity. A maximum spanning tree is a join tree exactly when its weight is ΣΩ(k_i)−Ω(lcm_i k_i). Indeed each prime-power digit appearing in t scopes contributes t−1 to the right side and at most t−1 to the tree weight, with equality exactly when its nodes induce a connected subtree. This detects actual cycles of dependency, unlike testing whether the pairwise gcd graph has triangles.

## The concrete banks

Each tape has eight conditioned phases, with identical effective periods on every phase:

* Field bank 13,29,43,59,71,79,83: 7,7,7,5,35,5,7.
* Square bank 7,13,29,59,71,79,83: 1,91,203,295,2485,395,581.

Both banks have a star rooted at 71. Project each read's passing residue set to gcd(k_i,35). All discarded prime factors in these banks are private to one read, so CRT extends any common z mod 35 surviving these projections to a single simultaneous exponent. This is an iff, not a relaxation. The hub's 71-adic digit in the square bank is private too. The 35 shared cells are a literal 5-by-7 CRT rectangle: nonhub reads delete whole rows or columns, while 71 supplies the arbitrary cell mask. The same rectangle works for all 24 conditioned branches and both banks.

Across the eight branches per tape, the number of permitted shared residues after each scan is [[[280,80,40,20,12,4,0,0],[280,160,80,60,24,16,8,0],[280,120,40,40,24,16,12,0]],[[280,140,40,20,12,4,0,0],[280,140,80,80,32,20,8,0],[280,140,60,20,12,8,8,0]]]. The leading 280 in each row is 8×35 before any read; the read order is the increasing prime order above.

## Link to rising Collatz packets

For the plus shortcut and x=8^k w−5 with w positive and odd (and x positive), a run of k copies of 110 ends at 9^k w−5. Any reverse-word address at that landing with at most 2k inverse odd steps therefore sees exactly the address at −5: its divisibility test depends only on the landing modulo 3^s for s inverse odd steps. The first genuinely variable ternary digit is at precision 3^(2k+1). This freezes eligibility, **not** the inequality that makes a rival smaller than the original seed, nor the freshness of a meeting. Those are separate checks. The useful next test is to keep the height interval on each frozen cylinder instead of asking the clock alone to certify a smaller join.

## Exact replay

```js
// Append after the setup in the cited replay, before its first final scan.
for (const h of [1,2]) {
  const bank=h===1 ? [13,29,43,59,71,79,83] : [7,13,29,59,71,79,83];
  const periods=bank.map(p=>{
    const q=BigInt(p)**BigInt(h), mask=new Set();
    for(let i=0n;i<q;i++) mask.add(i*i%q);
    let X=v_S,V=[];
    do { V.push(X[1]*X[1]%q); X=v_mul(X,v_U,q); }
    while(!((X[0]===1n&&X[1]===1n)||(X[0]===q-1n&&X[1]===q-1n)));
    return [p,q,mask,V];
  });
  const out=ts.map(t=>{
    const [F,A,B,ph]=v_classes(t), bases=getJoint(ph);
    if(bases.length!==8) throw Error('base count');
    return bases.reduce((sum,[r,M])=>{
      let live=Array.from({length:35},(_,i)=>i);
      const counts=[live.length];
      for(const [p,q,mask,V] of periods){
        const d=BigInt(V.length), k=d/v_gcd(d,M), g=Number(v_gcd(k,35n));
        const pass=new Set();
        for(let z=0n;z<k;z++){
          const i=Number(v_mod(r+M*z,d));
          if(mask.has(v_mod(F*(A*V[i]+B),q))) pass.add(Number(z)%g);
        }
        live=live.filter(z=>pass.has(z%g)); counts.push(live.length);
      }
      if(live.length) throw Error('unexpected survivor');
      return counts.map((n,i)=>n+(sum[i]||0));
    },[]);
  });
  console.log(h,out);
}
```
