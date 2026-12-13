# Sharp scalar seam probe banks over residue rings

Let R=Z/mZ, m≥2, and let the known seam baseline have equal numbers of named rows of each color in R^d, d≥2. An edit at v adds a nonzero linear form on colors to that row's covector, changing its scalar comparison with w by λ(v−w). A fixed bank of scalar comparison reads can recover the unchanged board or one edit, and detect any set of one or two distinct edited rows, with d(d+1)q/(2d+1)+O_(m,d)(1) reads. This leading coefficient is sharp for either task. Equality holds when the number of rows of each color is divisible by 2d+1.

This extends [Riemann's binary circuit-lift bank](https://github.com/eliottcassidy2000/math/blob/df870df4fa7fda1f4a0b7f907e9c31be1f248926/research/additive-seam-direct-edge-banks-all-quotient-dimensions.md). Use c_0,…,c_d consisting of the standard basis followed by its sum. Any d vectors form an R-basis, and the relation has unit coefficients (1,…,1,−1). Consequently the whole circuit reports no nonzero singleton, also in rings with zero divisors. Use d+1 low types i and d high types j, each with one row of every color x. Query low(i,x)–high(j,x+c_((i+j) mod(d+1))). The low star sees a negated basis; the high star sees the circuit. A response supported on at least two edges identifies its center by intersection, and a singleton identifies the unique low endpoint. The star then gives the full form. Two distinct edited rows cannot cancel because their nonempty supports cannot coincide; opposite scalar signs cannot change that argument. For bounded leftovers, one color-layer can use Cayley shifts ±c_i, so it has a basis in its star and no singleton: any extra negative-direction report has a nonzero counterpart on its positive direction. This leaves the same leading term.

For the lower bound a star must generate R^d. Otherwise some prime p dividing m sees deficient span by CRT and invertibility of d-column minors locally at prime powers. A nonzero annihilating form mod p lifts by multiplication by m/p to a nonzero annihilator over R. Thus the minimum degree is d, and each degree-d star is a basis. Two adjacent degree-d rows can isolate their common edge with equal scalar responses (recovery collision) or opposite responses (two-edit cancellation). If a is the number of degree-d rows, they must be independent, yielding sum of degrees at least max((d+1)q−a,2da). Minimize over a and divide by two.

The known scalar baseline is essential: subtracting it produces a linear signal. This does not give a bank for zero/nonzero flags over odd or composite moduli, nor assert that any given scalar baseline is optimal.

## Exact packet controls

For d=2, moduli 2,3,4,6, the code checks every nonzero single-row form for injectivity and for distinct-center noncancellation.

```js
for(const m of [2,3,4,6]){
 const mod=x=>(x%m+m)%m,C=[[1,0],[0,1],[1,1]];
 const Q=Array.from({length:m*m},(_,a)=>[a%m,Math.floor(a/m)]);
 const pack=(i,x)=>i*m*m+x[0]+m*x[1];
 const g=Array.from({length:5*m*m},()=>[]);let edges=0;
 for(let i=0;i<3;i++)for(let j=0;j<2;j++)for(const x of Q){
  const c=C[(i+j)%3],u=pack(i,x),v=pack(3+j,x.map((a,k)=>mod(a+c[k])));
  g[u].push([edges,c.map(z=>-z)]);g[v].push([edges,c]);edges++;
 }
 const seen=new Map(),neg=new Map();
 for(let row=0;row<g.length;row++)for(const [a,b] of Q.slice(1)){
  const sig=g[row].map(([i,[x,y]])=>[i,mod(a*x+b*y)]).filter(e=>e[1]);
  if(!sig.length)throw Error("invisible");
  const p=JSON.stringify(sig),n=JSON.stringify(sig.map(([i,y])=>[i,mod(-y)]));
  if(seen.has(p)||neg.has(p)&&neg.get(p)!==row)throw Error("collision");
  seen.set(p,row);neg.set(n,row);
 }
 if(edges!==6*m*m)throw Error("edge total");
 console.log({m,rows:g.length,edges,signatures:seen.size});
}
```
