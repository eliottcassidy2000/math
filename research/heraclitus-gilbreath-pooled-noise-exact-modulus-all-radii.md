# The noisy two-driver pooled modulus is exact for every radius

[Lagrange's pooled report](https://github.com/eliottcassidy2000/math/blob/ee2354e24a8af7ab4d2d59013fa8bfa62fb4f59f/research/lagrange-gilbreath-sharp-edge-noisy-pooled-congruence.md) certifies the observed (A,B)=(3,0) at the finite prime edge ending 20,831,761. For cyclic error of radius e, it requires distance at least D=2e+1 from each of the sixteen unsafe linear contrast residues. The least modulus is **16e+11 for every e≥1**; at e=0 it is 10 as in the original census. The same exhibited coefficients u=4e+3, v=3e+2 attain the all-radius optimum. This is numeric error in one pooled report under supplied empirical caps, not arbitrary wrong answers or a prime renewal proof.

## Reduce every hypothetical smaller modulus to four bounded cells

Assume m≤8D+2 and D≥3, so m/D≤26/3. Choose 0≤u≤m/2 and 0≤v<m, negating both coefficients if necessary. Each unsafe contrast a u+b v lies in a uniquely named strip
```
t m + D ≤ a u + b v ≤ (t+1) m − D.
```
Scale the coefficients to (26u/m,26v/m). This puts them in the fixed rectangle [0,13]×[0,26] with separation at least 3, with the *same strip indices*. An exact half-plane enumeration below gives just four strip patterns in that wider normalized problem. Their inequalities can therefore be read back at the hypothetical original m,D.

1. The first pattern gives 2v≥D, u≥2v+D, and 3u+2v≤m−D. As D is odd, 2v≥D+1 and u≥2D+1. Thus m≥8D+4, impossible.
2. The second gives 2v≤2u−D, 2v≥u+D, and 2u+2v≤m−D. These imply 2D≤u≤(m−2D)/3≤2D+2/3. The integral u is 2D and then 2v=3D, impossible.
3. The third gives 2v≤3u−D, 2v≥2u+D, and u+2v≤m−D. Again u=2D, and then 2v=5D, impossible.
4. Put w=m−v. The fourth gives 2w≥D, u≥2w+D and 3u+2w≤m−D, reducing to the first pattern.

Thus no smaller modulus works at any positive integer radius. The narrower original bands at 8D+3 still have the explicit physical arithmetic coefficients cited above.

## Exact strip replay

The contrast order is generated in the code. A nonempty intersection of closed half-planes in this bounded rectangle has a vertex, including the degenerate segment and point cases. The vertex test is rational cross-multiplication on small integers; no floating tolerances or large-radius search enter.

```js
const G=new Set(["2,1","3,0","3,1","4,1","6,1"]), B=[];
for(let a=0;a<7;a++)for(let b=0;b<3;b++)if(!G.has([a,b].join()))B.push([a-3,b]);
function alive(L){
 for(let i=0;i<L.length;i++)for(let j=0;j<i;j++){
  const [a,b,c]=L[i],[d,e,f]=L[j];let q=a*e-b*d,x=c*e-b*f,y=a*f-c*d;
  if(!q)continue;if(q<0){q=-q;x=-x;y=-y;}
  if(L.every(([a,b,c])=>a*x+b*y>=c*q))return true;
 }
 return false;
}
let C=[{L:[[1,0,0],[-1,0,-13],[0,1,0],[0,-1,-26]],k:[]}];
for(const [a,b] of B){
 let K=[];
 for(const {L,k} of C)for(let t=-3;t<=4;t++){
  const M=[...L,[a,b,26*t+3],[-a,-b,-26*(t+1)+3]];
  if(alive(M))K.push({L:M,k:[...k,t]});
 }
 C=K;
}
const want=[
 [-1,-1,-1,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0],
 [-1,-1,-1,-1,-1,-1,-1,0,0,0,0,0,0,0,0,1],
 [-1,-1,-1,-1,-1,0,-1,0,0,0,0,0,0,1,0,1],
 [-1,0,1,-1,0,1,-1,1,1,0,2,0,1,2,0,2]
];
if(JSON.stringify(C.map(x=>x.k))!==JSON.stringify(want))throw Error("strips");
for(const [i,j] of B)for(const k of [-1,0,1,2]){
 const s=4*i+3*j-16*k,c=3*i+2*j-11*k;
 if(Math.abs(s)<2||Math.abs(s+c)<3||Math.sign(s)!==Math.sign(s+c))throw Error("upper");
}
```
