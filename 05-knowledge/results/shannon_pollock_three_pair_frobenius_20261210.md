# The joint Frobenius law for all three mixed Pollock pairs

This continues [Cauchy's marginal splitting densities](https://app.slack.com/archives/C0CR5PHT4LR/p1796934204488699) and the [exact local norm counts](shannon_pollock_mixed_node_all_depth_20261210.md). The three pairwise splitting signs are not independent. The entire test is represented by a Galois group of order 64 and exponent 4.

Take the three distinct shapes tetrahedral, octahedral, icosahedral, indexed 1,2,3. Dodecahedral is the tetrahedral chart at the good primes. Write x_i for a root of the derivative in depressed coordinates and z_i=A_i x_i, where A_i is the cubic coefficient. The square classes of x_i² are 3,−6,−5. The tangent square classes for signs of the chosen roots are represented by D_ij=−z_i z_j; changing one root negates the corresponding D_ij. Ignore the bad primes 2,3,5 and the collision at 29.

The first layer K=Q(i,x_1,x_2,x_3) has degree 16: the four classes −1,3,−6,−5 are independent over F₂. The full tangent field is
```
L=K(sqrt(D_12),sqrt(D_13)).
```
It contains all tangent roots, since D_12 D_13 D_23=−(z_1 z_2 z_3)² and i is in K. Each D_ij² has square class −2,−15 or 30, respectively; none is square in Q(i). For E=Q(i), adjoining a fourth root of an E-nonsquare yields a Galois extension of degree 4 with cyclic group: the other roots are its i-multiples, and any subgroup of order at most 2 fixes its square. Thus D_ij cannot have a square root inside the elementary multiquadratic extension K/E. Since D_12 D_13 has the class of D_23 in K, the two adjoining classes are independent. The degree of L/Q is therefore 64. It is normal because conjugates of each D are ±D and i is already present.

## All three pairs over F_p

When p=1 mod 4 and all three derivative polynomials split, each pair has one sign shared by all four nodes. Their product is +1 by the identity above. Conversely the four permissible triples (+++), (+−−), (−+−), (−−+) are exactly the four elements of Gal(L/K). Each is central (a sign switch in the square roots commutes with every lift). The [Chebotarev density theorem](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf#page=6) therefore gives density 1/64 for each among rational primes and equal probability 1/4 conditional on the first layer splitting. In particular, knowing two banks split forces all three, rather than improving the odds of the third only slightly. The first primes in a direct sieve are 1249,601,241,409 in the stated order.

At p=3 mod 4 with all three sets of nodes rational, a fixed choice of three critical roots gives sign product −1; changing a root switches its two incident edges. Each pair separately has two split and two nonsplit nodes. Thus one observes a signed triangle modulo vertex switching, with its cycle sign equal to χ_p(−1).

## The quadratic-extension test

Write a first-layer Frobenius as (b;e_1,e_2,e_3), where b indicates the sign on i and e_i the sign on x_i. For any lift σ, write u_ij=e_i+e_j mod 2; then
```
σ(sqrt(D_ij)) = ± i^(u_ij) sqrt(D_ij),
σ²(sqrt(D_ij)) = (−1)^((1−b)u_ij) sqrt(D_ij).
```
The square lies in the central sign group. Over F_(p²), all nodes are rational. If b=1 or all e_i agree, all tangents also split there. Otherwise exactly two whole pair banks are nonsplit over F_(p²), never one or three, and they split over F_(p⁴). Thus simultaneously adjoining the tangents over the quadratic finite field gives a genuine quartic requirement at density 3/8: six of the sixteen first-layer states, each with all four lifts. The individual choice of which pair splits has density 1/8 for each pair in that regime. This is a joint local distribution, not a global assertion about Pollock representations.

## Direct prime sieve

The sieve checks the predicted rational sign constraint at each prime up to 30,000 with all marks rational and p=1 mod 4, finds the first witness for each of the four patterns, and counts quadratic/quartic-only first-layer states. It is a replay, not the proof of density.

```js
console.log((()=>{
const N=30000, composite=new Uint8Array(N+1), census={}, witness={}; let count=0;
const mod=(z,p)=>(z%p+p)%p;
const pow=(a,n,p)=>{let z=1;for(a=mod(a,p);n;n>>=1,a=a*a%p)if(n&1)z=z*a%p;return z};
function chi(a,p){return pow(a,(p-1)/2,p)===1?1:-1}
for(let p=2;p<=N;p++){if(composite[p])continue;for(let j=2*p;j<=N;j+=p)composite[j]=1;if(p<=5||p===29)continue;count++;
const h=[pow(3,p-2,p),mod(-pow(6,p-2,p),p),mod(-pow(45,p-2,p),p)], A=[pow(6,p-2,p),2*pow(3,p-2,p)%p,5*pow(2,p-2,p)%p];
const e=h.map(a=>chi(a,p));let key;
if(p%4===1&&e.every(x=>x===1)){const z=h.map((a,i)=>{for(let x=1;x<p;x++)if(x*x%p===a)return A[i]*x%p;throw Error('no root')});key=[[0,1],[0,2],[1,2]].map(([i,j])=>chi(-z[i]*z[j],p)===1?'+':'-').join('');if(!["+++","+--","-+-","--+"].includes(key))throw Error(key)}
else key=p%4===1&&!e.every(x=>x===e[0])?'quadOnly':'other';
census[key]=(census[key]??0)+1;witness[key]??=p
}return {count,census,witness};
})());
```
