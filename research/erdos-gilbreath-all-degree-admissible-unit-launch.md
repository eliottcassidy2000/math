# Three colliding residues give admissible synchronizer launches in every degree

**Proved for prescribed offset patterns, with a finite consecutive-prime census for the cubic family.** The [quadratic falling-launch classification](https://github.com/eliottcassidy2000/math/blob/c4c3db07dc2c6697385d359f6090c8f5b1e839d4/research/cauchy-gilbreath-admissible-quadratic-synchronizer-classification-eight-gaps.md) uses a unit change surviving the last polynomial difference. In degree at least three, the prime-wheel obstruction can be removed by three colliding input labels rather than the quadratic discriminant. The degree is a real parameter, not a coincidence of a numeral.

For integers d≥3, a≥1, r≥1 let F(i)=r i^(d−2)(i²−1). Use the increasing even offsets proportional to F(a),F(a+1),…:
```
2F(a)+2epsilon, 2F(a+1), 2F(a+2), ...     epsilon = ±1.
```
Translate the first offset to zero if desired. Every finite prefix is admissible, and the moving new-only boundary is exactly **1 at all times t≥d+1** (t counts appended half-gaps). There is no height assertion on the first d times.

## The two separate reasons

* **Admissibility.** At every odd prime p, the full polynomial mod p has three *distinct* arguments −1,0,1 with the same value. Its image misses at least two residues, so throwing in one changed launch still leaves at least one absent. At p=2 all offsets are even. This works whether or not the leading coefficient vanishes mod p and for either launch sign. The same collision argument can cover a polynomial with a different triple of equal-value arguments whenever their differences are units at the prime under test.
* **The pulse.** F(a+j) has nonnegative integer coefficients in j and positive leading coefficient. Every baseline forward difference through order d is a positive integer on j≥0. The half-gap word is the first forward difference, with a single error −epsilon in its first place. Until order d−1 on the half-gap word, consecutive unsigned difference rows are the ordinary signed differences: the altered first entry differs by at most one from a baseline that is at least one. At order d, the baseline vanishes and the unsigned first entry is exactly one. The row (1,0,0,…) reproduces that first entry forever. Hence any finite prefix of t≥d+1 has apex one. This uses the marked split between the launch perturbation and the polynomial tail, not just parity.

After the first d times, the [linear diagonal pulse erasure](https://github.com/eliottcassidy2000/math/blob/48ccec2cdab1b20330ab2e31fdcdfdc682596d7c/research/erdos-gilbreath-diagonal-maxima-linear-synchronizer.md) applies with whatever cap has been verified on the old-dependent suffix at that reset. In particular, do not use the launch cap before the potentially hot initial apices without checking it. Conditional on the full prime-tuple conjecture every fixed marked prefix can be realized with no interlopers: force each unmarked interior offset composite with its own fresh prime larger than the offset diameter; the marked linear forms remain admissible in the resulting progression. This neither proves any long actual occurrence nor places one after a specified anchored state.

## Cubic control on genuine consecutive primes

For d=3, a,r arbitrary, the whole prime-gap word starts with 6ra(a+1)±2 and then has consecutive gaps 6r(a+1)(a+2),6r(a+2)(a+3),…. The exact census through ten million found **1,469 two-gap starts that stop there and two three-gap starts, neither reaching the permanent pulse**. Both three-gap runs have (a,r)=(1,1), gaps (10,36,72), and start at 1,290,673 and 5,350,021. The quadratic family is better on this finite range; the new benefit is an unconditional all-degree *admissibility* mechanism, not a longer observed synchronizer.

```js
const X=10000000,A=new Uint8Array(X+1),P=[];
for(let p=2;p<=X;p++)if(!A[p]){
 if(p>2)P.push(p);for(let j=p*p;j<=X;j+=p)A[j]=1;
}
const hist={},three=[];
for(let i=0;i+2<P.length;i++){
 const g0=P[i+1]-P[i],g1=P[i+2]-P[i+1];if(g1%6)continue;
 for(let a=1;6*(a+1)*(a+2)<=g1;a++){
  const den=6*(a+1)*(a+2);if(g1%den)continue;
  const r=g1/den;if(Math.abs(g0-6*r*a*(a+1))!==2)continue;
  let n=2;while(i+n+1<P.length&&P[i+n+1]-P[i+n]===6*r*(a+n)*(a+n+1))n++;
  hist[n]=(hist[n]||0)+1;if(n===3)three.push(P[i]);
 }
}
if(JSON.stringify(hist)!=='{"2":1469,"3":2}'||three.join()!=='1290673,5350021')
 throw Error('cubic census');
```
