# Seven Boolean marks in two characteristic-13 coordinates

The [heptagon reduction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ce2b3b737d56a30de01855f7766d4b47c0ff98bf/sources/project11-boolean-box-characteristic-seven-heptagon-quotients.md) extends to a different exact range. For all translates of the Boolean d-box over F_13 at coefficient cap one, the first four full-translation quotient ranks carry precisely **3, 7, 10, 14** marks. Rank five carries at least 17 and at most 18, so the minimum rank is exact for every dimension through 17. This is the finite sharing test, not a selector construction.

## A short seven-mark certificate

Take columns
```
(1,0), (0,1), (2,0), (4,1), (8,1), (3,3), (6,6).
```
In fact their subset sums stay distinct modulo every integer modulus at least 13. Let s_i in {-1,0,1} be a difference between two subsets and put R=s_2+s_4+s_5, T=s_6+2s_7. Its second coordinate is R+3T, of absolute value at most 12. If it is zero modulo the modulus it is exactly zero, so T is 0, 1 or −1. Write E=s_1+2s_3, |E|≤3.
- If T=0, then s_6=s_7=0 and R=0. The remaining contribution 4s_4+8s_5 belongs to {0,±4,±8}; zero forces s_4=s_5=0. Consequently the first coordinate is at most 11 in magnitude, and it vanishes only if all signs vanish.
- If T=±1, then s_2=s_4=s_5=∓1. The first coordinate is E−9T, nonzero and at most 12 in magnitude.

The two coordinates have different functions: the second excludes large signed choices, and the first distinguishes every surviving choice. This is not a pair of independent three-bit binary encoders. Rank one carries three bits via 1,2,4. Direct sums give 10, 14, 17 at ranks 3, 4, 5.

## Upper bound and model

Coloring equivariant under all translations has a single color orbit: the ambient group acts transitively on the marks. The coloring is therefore the coset map of a subspace K, and no nonzero vector of K may lie in {-1,0,1}^d. Equivalently K is an independent set in the strong power C_13^d (two distinct tuples are adjacent when their coordinate differences all lie in that alphabet). Thus 13^(d−r)≤theta(C_13)^d. See [Lovász, On the Shannon Capacity of a Graph](https://www.sfu.ca/~mdevos/notes/semidef/lovasz-theta.pdf) for the odd-cycle value and tensor bound.

Here theta=13 cos(pi/13)/(1+cos(pi/13))<6.41: use pi>3.14 and the alternating cosine bound at 3.14/13 to get cos(pi/13)<0.972. The exact integer checks 1300^d>641^d·13^r at (r,d)=(1,4),(2,8),(3,11),(4,15),(5,19) yield the stated ceilings. Replacing 13 by a composite modulus in the explicit construction does not transfer the prime-field color-rank conclusion.

```js
const v=[[1,0],[0,1],[2,0],[4,1],[8,1],[3,3],[6,6]];
let S=[[0,0]];
for(const [a,b] of v)S=S.concat(S.map(([x,y])=>[x+a,y+b]));
for(let m=13;m<=100;m++)
  if(new Set(S.map(([x,y])=>[x%m,y%m].join())).size!==128)throw Error(m);
for(const [r,d] of [[1n,4n],[2n,8n],[3n,11n],[4n,15n],[5n,19n]])
  if(1300n**d<=641n**d*13n**r)throw Error(r);
```
