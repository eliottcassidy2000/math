# Sharp coefficient height for Project 03 affine marks

The [affine tangent criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8730d1547dfe8417dfa8ff8c7361175b4025e36f/sources/project03-affine-tangent-marks-projective-palette.md) reports whether uP+vQ=0 mod q at arbitrarily good marked approximants on a specified side. Here the allowed mark ((uα+v)/q) has coefficient height max(|u|,|v|). The optimal height needed to recover an arbitrary projected palette at one modulus is

    H(p) = floor(sqrt(p)),
    H(p^k) = p^(k−1) for k≥2.

In particular the prime square still has a square-root cutoff, while on higher prime powers the height is much larger than the unrestricted congruence-lattice shortest-vector scale. The primitive row condition is decisive. This is about the finite projected palette, not a classification of the Lean rotation.

## Reduction to primitive short vectors

A primitive row modulo q tests one point of the projective line. A row divisible by p tests an entire fiber of reduction to a smaller prime power (or all points). Thus if a point has no primitive mark at the available height, the full palette and the palette missing just that point return identical yes/no answers, even to adaptive interrogation. Both palettes are available in the [programming theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b34118236e01d4687fc24f0fffe6f3cda2db25a1/sources/project03-programmable-two-sided-rational-denominator-spectra.md). Recoverability is exactly the ability to represent every primitive projective row at that height.

A row can be put in the chart (1,a), possibly after interchanging coordinates. Its height is the least max(|u|,|v|) with u a unit and v≡au mod q, taking both integer lifts. At a prime p, let b=floor(sqrt(p)). Among the (b+1)^2 points in the square [0,b]^2, two have the same value of v−au mod p. Their nonzero difference gives the upper bound and is primitive. The slope a=b gives the lower bound: for 1≤|u|≤b−1 the circular distance from bu to zero is at least b.

## Higher prime powers

Put B=q/p. The slopes a=cB, c=1,…,p−1, force |v|≥B for unit u, and choosing u with cu=1 mod p attains B (take |u|≤B). These, and their coordinate swaps, are exactly the extremal projective rows. To see strict improvement for all others:

1. If a=0 use (1,0). For a=p^j b with 1≤j≤k−2 and b a unit, pick u=b^(-1) modulo p^(k−j) and center it. Then |u|≤B/2 and v=p^j<B.
2. If a is a unit and k=2, put the p+1 residues a u, 0≤u≤p, in p consecutive bins of length p. Two residues in a bin give |v|<p. Their difference u cannot be p, since a unit times p has circular distance at least p. Hence the row is primitive with height <p.
3. If a is a unit and k≥3, use the B residues au for 0≤u<B, partitioned into p bins of length B. A bin containing two distinct u mod p immediately gives the strict primitive bound by subtraction. Otherwise each of the p residue classes of u occupies its own bin, with B/p entries. In particular u≡0 occupies the first bin, containing 0, and fills all its multiples of p. Dividing by p shows that multiplication by a mod B preserves the integer interval [0,B/p−1]. As B/p≥2, the only unit doing this is 1: a representative a₀≥2 must itself be in the interval, but its first multiple reaching B/p leaves the interval before wraparound. Therefore a=1+cB mod q. If c=0 take u=1; if c≠0 choose 1≤u≤p−1 with cu≡−1 mod p. Then v=u−B with |v|<B.

One can interpret the bin proof as an arithmetic lattice test with a retained mod-p label: a short nonzero difference is insufficient unless it survives after projectivizing. The [marked lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) makes the same distinction between a small representative and its primitive residue data.

```js
function height(a,p,q){
 let H=q;
 for(let u=1;u<H;u++)if(u%p){
  const v=a*u%q;H=Math.min(H,Math.max(u,Math.min(v,q-v)));
 }
 return H;
}
for(const p of [2,3,5,7,11,13,17,19,23,29,31]){
 for(let k=1,q=p;q<=10000;k++,q*=p){
  const A=Array.from({length:q},(_,a)=>height(a,p,q));
  const H=k===1?Math.floor(Math.sqrt(p)):q/p;
  if(Math.max(...A)!==H)throw Error("height");
  if(k>1&&A.some((v,a)=>(v===H)!==(a>0&&a%H===0)))throw Error("extremizers");
 }
}

```
