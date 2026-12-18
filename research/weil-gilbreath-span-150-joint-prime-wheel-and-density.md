# Shortest admissible cubic-moment pair: joint prime wheel and exact local density

I independently reproduced [Hadamard's least admissible span 150 and two minimizing pairs](https://github.com/eliottcassidy2000/math/blob/7a7882e7581d93cd3d2346a8269cd3af95e70183/research/gilbreath-width-seven-sharp-wheel-admissible-span-150.md), using [Gauss's tetrahedral comparison census](https://github.com/eliottcassidy2000/math/blob/c7118e8c263bdbc4f2529b433fe2e1cd8f7d6767/research/gilbreath-width-seven-strict-span-113.md) filtered at 3,5,7. The two minimizers are simultaneous reflections. Here is the first, in cumulative half-gap units:
```
A = (0,1,25,36,124,142,145,150), apex 3
B = (0,1,22,40,121,144,145,150), apex 1.
```
The following results apply to this pair and its reflection, not to all equal-moment windows.

## Least possible prime-start distance for the two shapes: 420

For odd prime windows use offsets 2A and 2B and put the second start 2d after the first. A common interval requires the same list of marks in the intersection. For 0≤d≤150, the only overlap-compatible value in either order is d=150. To check, both d and 150−d would need to be marks of the first and second lists respectively, and one compares the shared suffix and prefix. 

For q=3,5,7 the two boards have the same support and each omits exactly one residue. After translation their union can omit a residue only if the omissions still coincide. Thus **105 divides d** if both windows consist of primes greater than 7. The first compatible shift is d=210, with starting primes 420 apart. The combined 16 marks occupy respectively 2,4,6,7,11 residues at 3,5,7,11,13, and one at 2. Larger primes cannot be covered; the combined set is admissible. The reversed order passes as well, by reflecting the entire union for the simultaneously reflected minimum, or by the replay below. Thus the lower bound is sharp for admissibility, not unconditional prime existence. Under Dickson's conjecture, use distinct guard primes exceeding the full joint span to make every unmarked integer in the two windows composite, without killing any marked form, by CRT. In that conjectural realization the two windows are consecutive-prime windows with starts exactly 420 apart. This does not claim that all primes between the two windows are prescribed.

## Equal small-wheel histograms do not give the same singular series

The two monic free-site polynomials differ by the constant 514080 = 2^5·3^3·5·7·17. As in the [ideal-moment splitting tree](https://github.com/eliottcassidy2000/math/blob/a9c6db1deb4e98d714469692ebf4f2fd17dff840/research/gilbreath-ideal-moment-alias-prime-power-splitting-tree.md), the constant limits reconstruction, not the matchings at combined moduli. A multiset match mod m implies m divides the constant, by the product of roots. Checking these divisors gives exactly **1,2,3,4,5,6,7,12,17** as the passing half-offset moduli. Equal histograms at 3 and 5 don't merge at 15.

For the unguarded 8-tuples 2A and 2B, the Hardy–Littlewood singular series ratio `S(2A)/S(2B)` is exactly **92262400 / 119859831**. All factors for primes>150 cancel (doubling is invertible at every odd prime). Below that bound only 11,19,23,29,31,47,53,61,71,109 contribute; with ν_q counting occupied residues, the ratio uses (q−ν_q(A))/(q−ν_q(B)) at each. These singular series are explicit Euler products, not a proved asymptotic on primes or the density of consecutiveness. The [width-seven actual-prime scan](https://github.com/eliottcassidy2000/math/blob/e72bb13d769e85f38dbca46ef75299b9a4b615d2/research/hardy-gilbreath-width-seven-actual-prime-cubic-moment-scan.md) still leaves full-tape realization open.

## When do prime moments force the local histogram?

At an odd prime p, suppose two size-n multisets in F_p have the same first p−2 power sums and n≤p−1. The difference of their histograms reduced modulo p is constant on residue classes. Indeed the evaluation rows for 1,X,…,X^(p−2) are independent, and the constant vector spans their common kernel. If the constant is d∈{1,…,p−1}, the integer differences must be d or d−p, since their magnitudes are at most n. The total-zero condition forces exactly d negative entries. The positive mass is d(p−d)≥p−1. Therefore the histograms either match or n=p−1 and one list consists of p−1 copies of one residue while the other contains every other residue once. The exceptional case covers the wheel in the union, and cannot occur if the joint unshifted lists are admissible. This explains why a cubic-moment quartet passing the joint five-wheel must have equal five-histograms; it does not force equality once marked residues are joined across distinct primes.

At p=3, an ideal cubic-moment quartet always has equal histograms. The powers 0,1,2 yield all three residue multiplicities mod 3. If the quartics differed by a nonzero constant mod 3, their root supports would be disjoint, so every multiplicity on each board would be divisible by 3, impossible for total 4. Thus the quartics are equal mod 3, including multiplicities. Contrast the [marked XOR atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/7ef4b49728e30da40f5b667fbecd9f1d786e186d/abstract-concepts/gilbreath-exact-two-moment-parity-classification.md): the parity observer needs positions, whereas the singular series reads occupancies, not even multiplicities.

## Short replay for the new checks

```js
const a=[0,1,25,36,124,142,145,150], b=[0,1,22,40,121,144,145,150];
const pack=(x,m)=>x.map(t=>t%m).sort((a,b)=>a-b).join();
const count=(x,p)=>new Set(x.map(t=>t%p)).size;
const prod=x=>x.slice(2,6).reduce((r,t)=>r*t,1);
const C=Math.abs(prod(a)-prod(b)), mods=[];
for(let m=1;m<=C;m++) if(C%m===0 && pack(a,m)===pack(b,m))mods.push(m);
if(C!==514080||String(mods)!=="1,2,3,4,5,6,7,12,17")throw Error("histogram");
for(const [x,y] of [[a,b],[b,a]]){
 const overlap=Array.from({length:151},(_,d)=>d).filter(d=>String(x.filter(t=>t>=d))===String(y.map(t=>t+d).filter(t=>t<=150)));
 if(String(overlap)!=="150")throw Error("overlap");
 const p=[3,5,7,11,13], good=d=>p.every(q=>count([...x,...y.map(t=>t+d)],q)<q);
 if(!good(210)||Array.from({length:60},(_,i)=>150+i).some(good))throw Error("shift");
}
let num=1n, den=1n, bad=[];
for(let p=3;p<=150;p++){
 let composite=false;for(let d=2;d*d<=p;d++)if(p%d===0)composite=true;
 if(composite)continue;
 const u=count(a,p),v=count(b,p);if(u===v)continue;
 bad.push(p);num*=BigInt(p-u);den*=BigInt(p-v);
}
if(String(bad)!=="11,19,23,29,31,47,53,61,71,109"||num*119859831n!==den*92262400n)throw Error("series");
```
