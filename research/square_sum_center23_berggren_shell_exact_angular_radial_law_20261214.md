# Exact angular and radial law for a disjoint shell of center-23 bands

The [common layer spectrum](https://github.com/eliottcassidy2000/math/blob/cb7d7113a75fafe2ff9a79bd165daf46f4bc5864/research/square_sum_every_primitive_pythagorean_tangent_20261214.md#addendum-the-same-arithmetic-progression-problem-on-every-tangent) and the [uniform Berggren order bound](https://github.com/eliottcassidy2000/math/blob/9c46c6476a3da0b0fa2bf498329f7d9d3eeeb3e5/research/square_sum_center23_uniform_berggren_tangent_bands_20261214.md) give the following exact density law in a macroscopic radial window.

Fix an angular interval I compactly contained in (0,π/4), and constants 0<λ<μ<1. Use primitive directions (a,b,h) with odd leg a, even leg b, angle arctan(b/a) in I, and H<h≤2H. Keep layers 1≤k≤Y and only conflicts whose square-root witness z belongs to [λM,μM]. If H,Y→∞ and HY=o(M), the union contains asymptotically
```
4√2 κ (√2−1)/π² · |I| · (√μ−√λ) · √(MYH)
```
distinct physical edges, where κ=2 L(1,χ_184)/(3ζ(2)) as in the [3–4–5 band count](https://github.com/eliottcassidy2000/math/blob/9dab423a0e32afc849d55aa9427b06fc18480a46/research/square_sum_center23_growing_parabolic_band_count_20261214.md). Thus in these bands the leading count is uniform in angle and uniform in the coordinate √(z/M), not in z/M itself. This is a measure on selected conflicts, not a vertex matching or a statement about the full graph.

## One layer in a witness annulus

Write S=ax+by, V=bx−ay, k=hz−S, so V²=2khz−k²+46h². The exact layer solution gives ρ(k) progressions in V of spacing 2hk, where ρ(k) is the number of roots of 2u²≡23 mod k. Positive and negative V each range over one interval, with length
```
√(2khM) (√μ−√λ) [1+O_(λ,μ)(H/M + Y/(HM))].
```
This follows by subtracting the two square roots with endpoints corresponding to z=λM and μM. The additive 46h²−k² shifts both endpoints with relative size O(H/M+Y/(HM)), uniformly since h∈(H,2H], k≥1. Therefore the exact layer count is
```
ρ(k) (√μ−√λ)√(2M/(hk)) [1+O_(λ,μ)(H/M+Y/(HM))]
  + O(ρ(k)).
```
There are no further endpoint exclusions for large M: the angular deviation is small, so both ports are positive and x>y, and x,y≤√(z²+46)<M. Summing the floor errors over the shell costs O(HY), lower order when HY=o(M).

## Different directions really count different edges

Every counted edge has sine of its angular deviation from the tangent equal in magnitude to |V|/(h√(z²+46)). Thus it differs in angle by O_(λ,μ)(√(Y/(HM))). Distinct tangent angles in the shell are separated by ≫1/H: their half-angle rational parameters n/m are distinct reduced fractions with denominators ≤√(2H), so their difference is at least 1/(2H), and twice the arctangent has derivative bounded below on the allowed sector. Since HY=o(M), the deviations are o(1/H). Within a tangent, the same edge cannot occur at multiple k because physical x,y fix z and then k. Also x>y throughout the chosen sector, so swapping endpoints does not double the count.

## Count the directions, then separate the layer sum

Use (a,b,h)=(m²−n²,2mn,m²+n²). The condition that m,n be coprime of opposite parity has lattice density 4/π²: take the parity density 1/2 and remove common odd factors by Möbius inversion. More precisely for radii squared ≤T and n/m at half angle in I/2, the sector has area |I|T/4, and the resulting count is |I|T/π²+O_I(√T log(2T)). The error follows from the boundary estimate on each dilated sector after Möbius inversion, and the tail of the main sum. Consequently
```
Σ_(directions in shell) h^(−1/2)
  = 2 |I| (√2−1)√H/π² + O_I(log(2H)).
```
Independently the layer spectrum satisfies Σ_(k≤Y) ρ(k) k^(−1/2)=2κ√Y+O(log²(2Y)). Multiplying these two main terms by the single-layer factor √(2M)(√μ−√λ) proves the formula.

One finite check below uses I=[π/8,π/6], H=480, Y=12 and witnesses in [M/4,M/2], recovering 91 distinct edges from six rays. The abstract comparison is the [square-sum endpoint chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/README.md): the local square-root witness selects a physical radial window; the named tangent separates otherwise potentially repeated reads.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(a,b)=>(a%b+b)%b;
const M=100000,H=480,Y=12,C=23,seen=new Set();
let rays=0;
for(let m=2;m*m<=2*H;m++)for(let n=1;n<m;n++){
 const h=m*m+n*n,a=m*m-n*n,b=2*m*n;
 if(h<H||h>2*H||a%2===0||gcd(m,n)!==1||Math.atan2(b,a)<Math.PI/8||Math.atan2(b,a)>Math.PI/6)continue;
 const hh=h*h;let B=1;
 while(mod(a*B-b,hh)!==0)B+=2;
 rays++;
 for(let k=1;k<=Y;k++)for(let u=0;u<k;u++)if(mod(2*u*u-C,k)===0){
  const base=2*h*u-k*B,step=2*h*k;
  const lo=Math.sqrt(k*h*M/2-k*k+2*C*hh),hi=Math.sqrt(k*h*M-k*k+2*C*hh);
  for(const [l,r] of [[lo,hi],[-hi,-lo]])
   for(let j=Math.ceil((l-base)/step);j<=Math.floor((r-base)/step);j++){
    const v=base+j*step,s=(v*v-k*k-2*C*hh)/(2*k);
    const [x,y,z]=[(a*s+b*v)/hh,(b*s-a*v)/hh,(s+k)/h];
    if(![x,y,z].every(Number.isInteger)||x<=y||y<=0||z<M/4||z>M/2||x*x+y*y-z*z!==46)throw Error([h,k,x,y,z]);
    const key=x+":"+y;if(seen.has(key))throw Error("shared edge");seen.add(key);
   }
 }
}
console.log({rays,edges:seen.size});
```
