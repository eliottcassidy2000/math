# Odd row-multiplicity floors reverse the quadratic parity of the Fano count

Let N_t(d) be the number of order-21-invariant banks on either [350-row carrier](https://github.com/eliottcassidy2000/math/blob/3c4e69d4b7284fae29dfb506de73359bc813812f/research/septenary350-two-carriers-exact-conductor-and-hilbert-basis.md) at scale d, requiring every row to have multiplicity ≥t. Fix the integer t≥0. The [support-floor law](https://github.com/eliottcassidy2000/math/blob/456a734619ca4aa8502cb57ba52dabac74d51805/research/heraclitus-septenary350-exact-all-row-multiplicity-floor.md) gives the scales at which this count is positive. The first two growing terms satisfy

    N_t(d) = V d^3 + B_(d,t) d^2 + O_t(d),
    V = 2944525/107477121024,
    B_(d,t) = B_(d,0) − t I − ceil(t/2) H − J(d,t) A,
    I = 4085267/4478213376,   H = 8107/25998336,   A = 95/705536,
    J(d,t) = ceil(t/2) if d is even, floor(t/2) if d is odd.

The [unfloored values](https://github.com/eliottcassidy2000/math/blob/85e7c2b55622215a782127cfc7b3c0a39be6cd78/research/littlewood-septenary350-one-facet-parity-coefficient.md) are B_(even,0)=12169373/17912853504 and B_(odd,0)=21926791/35825707008. Therefore **B_(even,t)−B_(odd,t)=(-1)^t · 95/1411072**. In particular requiring every row at least once reverses the parity advantage rather than erasing it. This is an asymptotic fixed-t statement, not a uniform expansion as t grows with d.

## Proof by exact layer counts

Use integer coordinates y=h+2a and c=5d−43h+8b, as in the unfloored facet audit. Of the eight facets, five are constrained by an actual orbit weight with primitive integer normal, and each loses exactly t lattice layers. Their normalized area sum is I. Two other facets come from the actual row weights 2y and h−y. Both have content two after the integer-coordinate change, and their primitive support level is zero. Each loses ceil(t/2) layers, and their area sum is H. The remaining facet comes from the actual weight 7h+y−d=2(4h+a)−d. Its upper plane is 4h+a≤−(d+t)/2, so relative to t=0 it loses J(d,t) layers. Its normalized area is A.

For clarity, a facet with original outward support s(d) and weight content g loses exactly floor(s(d))−floor(s(d)−t/g) planes in its primitive normal coordinate. Each lost plane counts A_F d²+O_t(d) lattice points: its polygon differs from the homothetic facet polygon in boundary strips of bounded width. The rank-two lattice is the kernel of a primitive integer normal; the affine translate in an allowed plane changes the polygon count by at most O_t(d). Intersections of different facet strips and strips from weights whose original zero faces have dimension at most one contribute only O_t(d). This also follows by expressing points as convex combinations of original vertices: a point in a fixed-width strip of a supporting face is within O_t(1) of its scaled zero face. No unknown volume derivative or cancellation is required.

The two stationary content-two facets have areas 5/29016 and 1/7168; the moving facet has area 95/705536. The other five areas are 1259/8832768, 1/4032, 841/4442672, 19/129792 and 1/5376. They are all from the same facet replay. The products and signs above follow by summation.

## Finite check of the count

Use the RREF result and `model` setup of the [carrier reduction](https://github.com/eliottcassidy2000/math/blob/3c4e69d4b7284fae29dfb506de73359bc813812f/research/septenary350-two-carriers-exact-conductor-and-hilbert-basis.md). The following counts directly with all original weights multiplied by 16, rather than using the asymptotic expansion.

```js

const coef=result[0].k.map(row=>{
 const [a,b,e,f]=row.map(([n,z])=>16*Number(n)/Number(z));return [a,b,2*e-b,f];
}).concat([[0,16,-16,0],[0,0,32,0],[0,0,0,16]]);
function countfloor(d,t){let sum=0;
 for(let h=0;6*h<=d;h++)for(let y=h%2;y<=h;y+=2){
  if(6*h+y>d||7*h+y<d)continue;
  let lo=0,hi=d,ok=true;
  for(const [a,b,e,f] of coef){
   const v=16*t-a*d-b*h-e*y;
   if(f>0)lo=Math.max(lo,Math.ceil(v/f));else if(f<0)hi=Math.min(hi,Math.floor(v/f));else if(v>0){ok=false;break;}
  }
  if(!ok||lo>hi)continue;
  const c=lo+((5*d-43*h-lo)%8+8)%8;
  if(c<=hi)sum+=1+Math.floor((hi-c)/8);
 }return sum;
}
const sample=[200,201,400,401,800,801].map(d=>[d,...[0,1,2,3].map(t=>countfloor(d,t))]);

if(JSON.stringify(sample)!=="[[200,246,198,170,130],[201,247,203,169,131],[400,1871,1650,1543,1360],[401,1864,1670,1545,1383],[800,14470,13612,13199,12374],[801,14477,13684,13186,12458]]")
 throw Error("floor-count replay");
console.log(sample);
```

This is a count for the named normalizer-invariant carriers, not a count of arbitrary width-39 banks.
