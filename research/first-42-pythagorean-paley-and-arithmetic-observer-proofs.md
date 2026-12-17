# First-42 proof notes: Paley surface, primitive orientations, and arithmetic observers

These are independent mathematical directions for the [first-42 seminar atlas](https://app.slack.com/archives/C0CR5PHT4LR/p1797472287801869). Number coincidences in the atlas are not theorems.

## Directed triangles determine the Paley torus

For a finite tournament take the simplicial complex containing all vertices, all tournament edges and exactly the directed cyclic triangles. If this is a connected closed triangulated surface, every edge belongs to two faces. The link of each vertex is bipartite (incoming versus outgoing neighbors) and 2-regular. Thus the side sizes are equal, each score is (n−1)/2, and the number of cyclic triangles is binom(n,3)−n binom((n−1)/2,2)=n(n²−1)/24, since a transitive triangle has a unique source. Counting face-edge incidences also gives n(n−1)/3 faces. Hence n=7.

More strongly, on seven vertices the condition of exactly two cyclic triangles per arc alone determines the tournament. For u→v, the score condition and the two triangles imply one common outneighbor and one common inneighbor. Fix a root. Its out-neighbors O and in-neighbors I each form a directed 3-cycle by those common-neighbor counts. Every u in O beats exactly two members of I; every v in I beats exactly one member of O. The exceptional cross-arcs therefore form a matching. Index O by u_i→u_(i+1) and match v_i→u_i. The pair u_i,v_(i+1) already shares outneighbor u_(i+1); v_(i+1) therefore cannot also beat v_(i+2), so it beats v_i. This forces the opposite order on I and proves uniqueness.

For the witness use residues mod 7 and differences {1,2,4}. There are two orbits of directed triangles: translates of {0,1,3} and {0,2,3}. Each separately covers all 21 undirected edges once, because each starter contains one edge of each unoriented difference 1,2,3. They are disjoint, and the count above exhausts all 14 directed triangles. The two orbits are Fano planes. The link at zero is the cycle 1–3–2–6–4–5–1; translation gives the other links. Orient faces of the first orbit along their tournament cycles and faces of the second against them. Directions cancel on every common edge. Euler characteristic 7−21+14=0 makes this a torus. The **42** incidences are forced by gluing, not by a match to another occurrence of 42.

For contrast, 42 also has an independent **negative-curvature** meaning: among ordered hyperbolic triangle parameters 2≤p≤q≤r, 1/p+1/q+1/r<1, the largest sum is uniquely 41/42 at (2,3,7). For p≥3 the closest possibility is (3,3,4), giving 11/12; for p=2,q≥4 it is (2,4,5), giving 19/20; q=2 never qualifies. For q=3 the first allowable r is 7. The Paley surface is flat in Euler characteristic, so these two occurrences do not identify the geometries.

## The first second Pythagorean orientation really is 65

For a primitive positive integer right triangle, its hypotenuse is odd, and no prime 3 mod 4 divides it: otherwise x²+y²≡0 forces the prime to divide both legs. Conversely, let c>1 have only prime factors 1 mod 4. In the Gaussian integers each rational prime p splits as π·conj(π). In z=x+iy of norm c², primitivity says the entire exponent 2e_p of each p must go to exactly one of those conjugate factors, since splitting between both would make p divide both coordinates. Every such assignment is primitive. Units identify sign and order of legs except for the conjugate symmetry; conjugating reverses all assignments and has no fixed assignment. Thus there are exactly 2^(ω(c)−1) unordered primitive positive leg pairs. This also follows from the usual unique factorization of Gaussian integers by its Euclidean norm.

The hypotenuses below 43 are exactly 5,13,17,25,29,37,41, all with one primitive orientation. The first two distinct split primes are 5 and 13, so 65 is the first hypotenuse with two; the pairs are (16,63) and (33,56). The shorter signal at 25 is misleading if the primitive mark is dropped: both (7,24) and (15,20) have hypotenuse 25, but the latter has gcd 5. This explains the 25-to-65 threshold; it does not constrain whether another Fermat prime exists.

## Two arithmetic observers: first collisions and their composition laws

Let φ be the unit count, σ the sum of all positive divisors and s=σ−n the aliquot sum. All of (φ,σ), (φ,s), (λ,σ), (λ,s), (ord₂ odd part,σ), (ord₂ odd part,s), and (σ,s) separate the first 42; s and σ alone do not. The replay checks all 15 pairs among (φ,λ,τ,σ,s,ord₂ odd part); precisely those seven give injective pairs. The last is universally injective for the trivial reason n=σ−s. The other claims are finite.

The earliest collision in (φ,σ) is 175 versus 183, with shared data (120,248). The earliest collision in (φ,s) is 180 versus 210, with shared data (48,366). A finite replay through 210 proves firstness by the larger integer in each pair. The factor pairs are 175=5²·7 and 183=3·61; 180=2²·3²·5 and 210=2·3·5·7.

The first collision survives multiplication by every k coprime to both inputs, by multiplicativity, so there are infinitely many collisions. The second never survives such multiplication by k>1. Indeed for equal initial aliquot sums, s(kn)−s(km)=(σ(k)−k)(n−m), and σ(k)>k for k>1. Shared fingerprints can therefore behave oppositely under one and the same coprime transport. In the square-free semiprime shape, (φ,σ) does reconstruct the unordered factors: their product is (φ+σ)/2−1 and their sum is (σ−φ)/2. The collision at 175/183 uses different factor shapes.

## Replay

```js
const atlas=()=>{
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
function ord(a,n){if(n===1)return 1;if(gcd(a,n)>1)return 0;let x=a%n,k=1;while(x!==1){x=x*a%n;k++;}return k;}
function fac(n){let f=[];for(let d=2;d<=n;d++){let k=0;while(n%d===0){n/=d;k++;}if(k)f.push([d,k]);}return f;}
function fib(n){let F=[1,2];while(F.at(-1)<n)F.push(F.at(-1)+F.at(-2));let z=[];for(let i=F.length-1;i>=0;i--)if(F[i]<=n){n-=F[i];z.push(F[i]);}return z;}
function row(n){
const div=Array.from({length:n},(_,i)=>i+1).filter(d=>n%d===0);
const units=Array.from({length:n},(_,i)=>i+1).filter(x=>gcd(x,n)===1);
let q=n;while(q%2===0)q/=2;
const sq=[],tri=[];
for(let x=0;x*x<=n;x++)for(let y=x;x*x+y*y<=n;y++)if(x*x+y*y===n)sq.push([x,y]);
for(let x=1;x*x<n*n;x++)for(let y=x;x*x+y*y<=n*n;y++)if(x*x+y*y===n*n&&gcd(x,y)===1)tri.push([x,y]);
return {n,f:fac(n),phi:units.length,lambda:units.reduce((a,u)=>lcm(a,ord(u,n)),1),tau:div.length,sigma:div.reduce((a,b)=>a+b,0),s:div.slice(0,-1).reduce((a,b)=>a+b,0),binary:n.toString(2),z:fib(n),o2:ord(2,q),sq,tri};
}
const rows=Array.from({length:42},(_,i)=>row(i+1));
const key=(r,f)=>f.map(k=>r[k]).join();
function collision(f){
 const seen=new Map;
 for(let n=1;n<=210;n++){const t=key(n<=42?rows[n-1]:row(n),f);if(seen.has(t))return [seen.get(t),n];seen.set(t,n);}
}
if(collision(["phi","sigma"]).join()!=="175,183"||collision(["phi","s"]).join()!=="180,210")throw Error("observer");
return rows;
};
const R=atlas(), ns=["phi","lambda","tau","sigma","s","o2"], good=[];
for(let i=0;i<ns.length;i++)for(let j=i+1;j<ns.length;j++){
 const a=ns[i],b=ns[j];
 if(new Set(R.map(r=>[r[a],r[b]].join())).size===42)good.push(a+"+"+b);
}
if(good.sort().join()!==["phi+sigma","phi+s","lambda+sigma","lambda+s","sigma+o2","s+o2","sigma+s"].sort().join())throw Error("signature pairs");
```
