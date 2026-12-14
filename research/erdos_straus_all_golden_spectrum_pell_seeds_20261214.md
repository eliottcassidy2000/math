# Two infinite golden seed families in the short Type II Pell atlas

The [seed-one Fibonacci ray](https://github.com/eliottcassidy2000/math/blob/87dcf94e24ab9b4afe871eca373dd09e7741bf76/research/erdos_straus_entire_golden_pell_ray_20261214.md) is one member of an exact larger classification. Write x=m²n in the [reverse Pell atlas](https://github.com/eliottcassidy2000/math/blob/5a66eb9e28ee741a45a8eb6eb24358232d205f16/research/erdos_straus_reverse_pell_collision_atlas_20261214.md). The two-shear return has trace x+2 and determinant one. Its expanding multiplier is a positive integral power of φ exactly when one of the following holds:

* k odd and x=L_k², with expanding multiplier φ^(2k).
* k even and x=5F_k², with expanding multiplier φ^(2k).

Indeed the expanding multiplier φ^j gives trace φ^j+φ^(−j), which is irrational for odd j and equals L_(2k) for j=2k. The Fibonacci–Lucas identities give L_(2k)−2=L_k² at odd k and 5F_k² at even k. At m=4, the mod-4 period of the Fibonacci and Lucas pairs says precisely **k≡3 mod 6** in the first family and **k≡0 mod 6** in the second. Thus numerator four has a golden seed at every k divisible by three, with alternating square and five-times-square norm parameters.

For explicit coordinates, conjugate the two-shear return by t=√x·w. On (s,t) it is the square of
```
[0  1 ]
[1  √x]
```
whose eigenvalues are φ^k and −φ^(−k). With (s,w)=(1,1) at index i=0, Binet's formula gives
```
odd k:  s_i = F_(k(2i+1))/F_k
even k: s_i = L_(k(2i+1))/L_k
both:   w_i = F_(k(2i+2))/(F_k L_k).
```
The row modulus is x w_i²−s_i². Thus odd k splits it as an ordinary product of two integral Fibonacci expressions, whereas even k keeps it as a norm in Q(√5), with x a five-times-square. In the even branch every odd prime divisor splits in Q(√5), since the displayed norm equation gives a square root of 5 modulo that divisor, and the divisor is coprime to 5. At k=3 the first branch reduces to the consecutive factors F_(6i+4), F_(6i+5), reproducing 55 and 89 at the first nonordinary return. The assertion is about the spectral transfer and its integral coordinates, not a claim of integral conjugacy of arbitrary matrices with the same trace or of a first-witness theorem.

```js
const F=[0n,1n];for(let j=2;j<=1200;j++)F.push(F[j-2]+F[j-1]);const L=j=>j?F[j-1]+F[j+1]:2n;
let checks=0;
for(let k=1;k<=60;k++){
 if((L(k)%4n===0n)!==(k%6===3)||(F[k]%4n===0n)!==(k%6===0))throw Error("period");
 const x=k%2?L(k)**2n:5n*F[k]**2n;
 if(x!==L(2*k)-2n||(x%16n===0n)!==(k%3===0))throw Error("trace");
 let S=1n,W=1n;
 for(let i=0;i<9;i++){
  const j=2*i+1;
  const [s,w]=k%2?[F[k*j]/F[k],F[k*(j+1)]/(F[k]*L(k))]:[L(k*j)/L(k),F[k*(j+1)]/(F[k]*L(k))];
  if(k%2 ? S*F[k]!==F[k*j] : S*L(k)!==L(k*j))throw Error("odd coordinate");
  if(W*F[k]*L(k)!==F[k*(j+1)]||S!==s||W!==w)throw Error("even coordinate");
  if(x*W*W-S*S!==x*S*W-1n)throw Error("norm");
  if(k===3 && (4n*W-S!==F[6*i+4]||4n*W+S!==F[6*i+5]))throw Error("seed-one factors");
  S+=x*W;W+=S;checks++;
 }
}
console.log({checks});

```
