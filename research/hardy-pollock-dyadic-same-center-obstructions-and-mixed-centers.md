# Pollock: two dyadic same-center routes fail, even on explicit short sums

This develops the distinction in the [archived Pollock local unit tests and Moore parity](https://github.com/eliottcassidy2000/abstract-structures/commit/5d9c2f943ddd1640b0abce2f71babdff8b999c4e) and the [Berggren–Moore observer analysis](https://github.com/eliottcassidy2000/math/blob/a9b1c7410825222bc9d22d3e474d0416e174132b/research/berggren-pythagorean-moore-observer-lag.md). The useful two- versus three-branch analogue is exact here: two symmetric pairs leave a sum of two squares, and three leave a sum of three squares. They have different arithmetic obstructions, neither of which follows from a Moore graph's branching counts. No Pollock conjecture is settled by this note; [Brady's octahedral theorem](https://doi.org/10.1112/jlms/jdv061) already proves the seven-term statement above an explicit cutoff.

Write T_j=j(j+1)(j+2)/6 and O_j=(2j³+j)/3, allowing j=0 to pad a sum.

## The residue locks are exact

At center m−1, a tetrahedral symmetric pair differs from 2T_(m−1) by m·a². At center n, an octahedral symmetric pair differs from 2O_n by 4n·a². These identities are direct cubic expansions.

For dyadic m, the odd integers y in [1,2m−1] give T_y bijective modulo m. Indeed, the factor multiplying (y−z)/6 in T_y−T_z is odd when y,z are odd, so the difference has 2-valuation v₂(y−z)−1. For dyadic n, O_y is bijective modulo 4n on [0,4n−1]: in 3(O_y−O_z)=(y−z)(2(y²+yz+z²)+1), the second factor is always odd.

Thus at fixed dyadic center, the residual singleton's *canonical representative* is determined by the target. The remaining test is exact: a sum of two squares with offsets at most m−1, or three with offsets at most n, respectively. Choosing a noncanonical representative or mixing centers is outside this test.

## Infinite failures of the two centered routes

**Two pairs (tetrahedral).** For m=2^k≥8, take
```
A = 4T_(m−1) + T_(m/4−1) + (3/32)m³ = (293m³−272m)/384.
```
At center m−1 the canonical singleton is T_(m/4−1); its index is odd. The residual square sum must be (3/32)m²=3·2^(2k−5), impossible because the prime 3 has odd valuation in it. A smaller dyadic parameter h≤m/2 has maximum centered sum less than 4h³≤m³/2, using offsets ≤h−1 and singleton index ≤2h−1. A larger one has baseline at least 4T_(2m−1)>A. Hence every dyadic parameter fails. But exactly five terms suffice:
```
A = 2T_(5m/4−1) + T_(3m/4−1) + 2T_(m/2−1).
```
The leading 293 is the literal cube identity 5³+5³+3³+2³+2³=293. The first target is 385.

**Three pairs (octahedral).** For n=2^k≥2, take
```
B = 6O_n + 7n³ = 11n³+2n.
```
The singleton at center n is forced to index zero. The residual q=7n²/4 is of the form 4^a(8b+7), so it is not a sum of three squares. A smaller dyadic parameter h≤n/2 gives total at most 6O_h+12h³+O_(4h−1) < (176/3)h³+(10/3)h < B. The baseline for a larger parameter is at least 6O_(2n)>B. Yet
```
B = 2O_(2n)+4O_(n/2).
```
The first target is 92.

The counterexamples show exactly what is lost by compressing a covering argument to one dyadic center plus its canonical residue. A useful next target is to give the pair branches *different* centers while retaining a tractable residual form, rather than hardening this same-center decoder. These families are obstructions to a method, not counterexamples to the conjectures.

## Exact replay (Node.js)

```js
const T=x=>x*(x+1n)*(x+2n)/6n, O=x=>x*(2n*x*x+1n)/3n;
const mod=(x,m)=>(x%m+m)%m;
let residues=0, tapes=0;
for(let j=1;j<=14;j++){
 const n=1n<<BigInt(j), S=new Set();
 for(let y=0n;y<4n*n;y++)S.add(mod(O(y),4n*n));
 if(S.size!==Number(4n*n))throw Error("O permutation");
 S.clear();for(let y=1n;y<2n*n;y+=2n)S.add(mod(T(y),n));
 if(S.size!==Number(n))throw Error("T permutation");residues+=Number(5n*n);
}
for(let j=1;j<=100;j++){
 const n=1n<<BigInt(j), N=11n*n**3n+2n*n, q=7n*n*n/4n;
 if(N!==6n*O(n)+4n*n*q||N!==2n*O(2n*n)+4n*O(n/2n))throw Error("O identity");
 for(let h=1n;h<n;h*=2n)if(6n*O(h)+12n*h**3n+O(4n*h-1n)>=N)throw Error("O small");
 if(6n*O(2n*n)<=N)throw Error("O large");
 tapes++;
 if(j<3)continue;
 const m=n, y=m/4n-1n, A=4n*T(m-1n)+T(y)+3n*m**3n/32n;
 if(384n*A!==293n*m**3n-272n*m||A!==2n*T(5n*m/4n-1n)+T(3n*m/4n-1n)+2n*T(m/2n-1n))throw Error("T identity");
 for(let h=1n;h<m;h*=2n)if(4n*T(h-1n)+2n*h*(h-1n)**2n+T(2n*h-1n)>=A)throw Error("T small");
 if(4n*T(2n*m-1n)<=A)throw Error("T large");
 tapes++;
}
console.log({residues,tapes});
```
