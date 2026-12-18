# The two-billion-period Fano count has a six-step linear coefficient

Let A(d) be the count of nonnegative lifts on the named 392-row carrier with order-21 symmetry. The [exact Ehrhart count](https://github.com/eliottcassidy2000/math/blob/df5b0784b121f8a086e57546b53001b7c3345be6/research/septenary392-order21-ehrhart-exact-two-billion-period.md) has quasiperiod 1,971,122,580. Its coefficient periods split:

    A(d) = (168967/11826735480) d² + b(d) d + c(d).
    minimum periods:          1                   6    1,971,122,580

The large period lives entirely in the constant coefficient, not in the growing boundary correction. Explicitly:

| d mod 6 | b(d) |
|---:|---:|
| 0 | 353351 / 657040860 |
| 1 | 861407 / 5913367740 |
| 2 | −476687 / 5913367740 |
| 3 | 29887 / 65704086 |
| 4 | 337934 / 1478341935 |
| 5 | 6821 / 2956683870 |

The linear term even changes sign at residue 2. None of these statements says the bank count itself has period six, or changes the support or the positivity conductor.

## Face calculation

Use the ordinary integer lattice in (k,l), where u=4d+12k and v=364d+204k+480l. Divide the transformed rays by their heights to get the polygon. For each edge write the polygon inequality as n·x≤a with primitive outward integer normal n, and measure its length ℓ in units of the primitive vector along the edge. The six rows (n_x,n_y,a,ℓ) are
```
(-29, -70, 317/6, 1/6030)
(-155,-388, 291, 3/48508)
(1, -1, 1/3, 5/45612)
(33, 79, -179/3, 1/3780)
(69, 172, -129, 1/11610)
(-1, 0, 1/3, 1/2580)
```

The facet term in [Berline–Vergne's local Euler–Maclaurin formula](https://nicole.berline.perso.math.cnrs.fr/Berline-Vergne-Local%20Euler%20Maclaurin.pdf) is the edge length times the one-dimensional boundary factor 1/2−{da}. Its sign can be read from counting the last lattice layer: the last layer is at floor(da), losing {da} from the endpoint, and counting it with full weight adds half a layer. Vertices have dimension zero and contribute only to c(d). Thus b(d)=Σ_E ℓ_E(1/2−{da_E}), giving the table exactly. Since all six entries differ, six is its minimal period.

For the constant term, the known generating function has poles at all six primitive ray orders 60,2412,1629,84,135,258. Each order exceeds six, so subtracting the generating functions of the quadratic leading term and the period-six linear term leaves all six poles intact. A periodic sequence can have poles only at roots whose orders divide its period; hence c(d) has period divisible by their lcm. The full Ehrhart period supplies the matching upper bound.

This is one reason two cones with similar positivity behavior can count very differently: primitive facet distances price the growing edge term, whereas the denominators of the vertices can survive only in the bounded remainder. Retaining that remainder is essential if the goal is to recover the long clock.

## Exact facet replay

```js
const P=[[60,0,0],[2412,336,144],[1629,696,576],[84,36,36],[135,24,48],[258,0,48]]
 .map(([d,u,v])=>[d,(u-4*d)/12,(v-17*u-296*d)/480].map(BigInt));
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const abs=x=>x<0n?-x:x;
function f(a,b){const z=gcd(a,b);return b>0n?[a/z,b/z]:[-a/z,-b/z];}
const plus=([a,b],[c,d])=>f(a*d+b*c,b*d);
const E=P.map(([d,k,l],i)=>{
 const [e,a,b]=P[(i+1)%6];
 let x=b*d-l*e,y=k*e-a*d;
 const g=gcd(x,y);x/=g;y/=g;
 const [c,q]=f(x*k+y*l,d);
 if(P.some(([j,h,v])=>q*(x*h+y*v)>c*j))throw Error("outward orientation");
 const [r,s]=x?f(abs(b*d-l*e),d*e*abs(x)):f(abs(a*d-k*e),d*e*abs(y));
 return [x,y,c,q,r,s];
});
const B=Array.from({length:6},(_,j)=>E.reduce((v,[x,y,c,q,r,s])=>{
 const m=((BigInt(j)*c)%q+q)%q;
 return plus(v,f(r*(q-2n*m),2n*s*q));
},[0n,1n])).map(x=>x.join("/"));
if(B.join()!=="353351/657040860,861407/5913367740,-476687/5913367740,29887/65704086,337934/1478341935,6821/2956683870")throw Error("coefficient table");
```
