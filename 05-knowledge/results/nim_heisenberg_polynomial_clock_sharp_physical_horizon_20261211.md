# Six ticks, 22 vertices, and exactly three layers for the polynomial Heisenberg clock

For the [three-tap polynomial clock](./fermat_heisenberg_polynomial_tap_jordan_norm_20261211.md) (A=x+y-y^2) on 125 field words in characteristic five, the unrestricted minimum of 22 physical sensors can achieve the shortest possible **six ticks**. Moreover at six ticks all such readouts must occupy at least **15 distinct central fibers**, hence at least **three x-coordinate layers**. The same layout achieves all three minima for the central lift tested in the preceding note.

## The central-fiber time budget

Write (N=A-I), with coordinate read rows multiplied on the right, and (w=z-1) for a central generator (z). The polynomial norm calculation yields (w N^p=0), and (A^p=I+N^p) by the binomial identity. Thus rows at vertices in the same central fiber agree after applying (N^p): replacing (g) by (gz^j) changes the output by (g(z^j-1)N^p=0).

Suppose (s) vertex sensors meet (d) central fibers. Let (U) be their row span. Every round (p+j) lies in the sum of the already available round (j) and (UN^p A^j), whose dimension is at most (d). The resulting necessary geometric bound for (tge p) is

    rank after t rounds ≤ p·s + (t−p)·d.

This is a physical-site obstruction; arbitrary prescribed linear combinations are not measured by this fiber count. At (p=5,s=22,t=6), full rank 125 requires (d≥15). An x-coordinate layer contains only five fibers, so even scatter across two layers is insufficient. Independently, five ticks can give only 110 equations, and fewer than 22 sensors can never work because the clock has 22 Jordan chains at eigenvalue one. For reference the chain lengths are (10,10,10,8,7,5^{15},3,2); these do not themselves specify a vertex layout.

## Common three-layer certificate

In coordinates ((a,b,c)) with group law ((a,b,c)(a',b',c')=(a+a',b+b',c+c'+ab')), use index (25a+5b+c). The 22 read sites are

    0,1,2,4,9,10,11,15,17,22,27,30,37,43,44,45,51,54,55,61,68,70.

They meet all 15 fibers in the three x-coordinate layers 0,1,2. Exact row ranks after rounds 1 through 6 are (22,44,66,88,110,125). The same sites and ranks work after replacing (f) in (A=1+x-f) by (f+(z^{-1}-1)y^2+2(z^{-2}-1)y^3), the central perturbation of the preceding note written in the opposite central-generator convention. This is one common-layout certificate, not a universality assertion for all central lifts.

The observation calculation changes no graph arcs: each read is a coordinate of the actual convolution clock. The base clock has tournament-compatible positive-direction taps on the lexicographic Cayley graph, with field weights (1,1,-1); the central perturbation is simply a group-algebra stencil. This result is over F5 (and extends by scalars), not the binary cyclic Rule 30 board.

## Exact replay

```js
const rows=(function(){

const P=(p,b,T=p+2, perturb=0)=>{
const n=p**3, mod=x=>(x%p+p)%p, V=Array.from({length:n},(_,i)=>[(i/(p*p))|0,((i/p)|0)%p,i%p]),idx=(x,y,z)=>mod(x)*p*p+mod(y)*p+mod(z);
const Z=V.map(([x,y,z])=>idx(x,y+2,z+2*x));
const ext=V.map(([x,y,z])=>[[idx(x,y+2,z+2*x-1),-1],[idx(x,y+2,z+2*x),1],[idx(x,y+3,z+3*x-2),-2],[idx(x,y+3,z+3*x),2]]);
const X=V.map(([x,y,z])=>idx(x+1,y,z)),Y=V.map(([x,y,z])=>idx(x,y+1,z+x));
const rows=V.map((_,i)=>{let v=Array(n).fill(0);v[i]=1;
return Array.from({length:T},()=>{const w=Array(n).fill(0);for(let j=0;j<n;j++)if(v[j]){w[X[j]]=mod(w[X[j]]+v[j]);w[Y[j]]=mod(w[Y[j]]+b*v[j]);w[Z[j]]=mod(w[Z[j]]-v[j]);if(perturb)for(const [q,d] of ext[j])w[q]=mod(w[q]+perturb*d*v[j]);}let a=v;v=w;return a;});});
const inv=Array.from({length:p},(_,i)=>Array.from({length:p},(_,j)=>j).find(j=>mod(i*j)===1));
function rk(I,h=T){let bank=Array(n).fill(null),r=0;
 for(const i of I)for(let k=0;k<h;k++){let v=rows[i][k].slice();for(let j=0;j<n;j++)if(v[j]){
 if(bank[j]){let f=v[j];for(let q=j;q<n;q++)v[q]=mod(v[q]-f*bank[j][q]);}
 else{let f=inv[v[j]];for(let q=j;q<n;q++)v[q]=mod(f*v[q]);bank[j]=v;r++;break;}
 }}return r;}
return {rk,V,idx};};



const sensors=[1,9,10,15,22,27,30,37,43,45,51,55,61,68,70,17,4,2,54,44,11,0];
return [0,1].map(v=>{const {rk}=P(5,1,6,v);return Array.from({length:6},(_,i)=>rk(sensors,i+1));});
})();
if(rows.some(r=>r.join()!=="22,44,66,88,110,125"))throw Error(rows);
console.log(rows);
```
