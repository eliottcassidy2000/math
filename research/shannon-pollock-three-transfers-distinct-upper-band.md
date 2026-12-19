# Three transfers give distinct nonzero terms through the Pollock upper band

For any positive integer a and same-parity represented Q such that 7·79·97 divides Q and 27a²≤Q≤109a²/4, the split-center quartet a±x,3a±y has a representative with **four distinct shifted indices all at least 2**. This reduces the [four-transfer distinctness certificate](https://github.com/eliottcassidy2000/math/blob/42af6f23f3bc27526279cdc93c8a08696ac6e402/research/nemenyi-pollock-four-split-transfers-distinct-through-109-over-4.md) to three on the upper band. It does not assert the three-transfer bank works below 27 or that 53641 is the smallest possible modulus.

The key is to cover the circle once with an arc certifying both positivity and distinctness, rather than cover it twice with the entire positivity arc and then handle collisions. Fold a direction to its acute distance φ from vertical and require
```
(289/5000)√3 < tan φ < (21/200)√3 .
```
On the entire given norm band this gives |x|<0.935a and |y|>2.95a, hence |y|−|x|>2a. Thus neither within-pair nor cross-pair collisions are possible. The same angular bounds give |y|<3a−1 when a≥900; then positivity of all four terms follows from the inequalities and integrality. All inequalities are checked by squaring rational quantities below.

A split-prime factor at each of 7,79,97 can be transferred, using the squares of (5+√−3), (17+3√−3), (19+3√−3) as directions. The norms of the original elements divided by 2 are precisely the three primes. Unique factorization in the Eisenstein ring makes the three choices independent. The eight direction offsets are the subset sums of the three transfer angles, modulo 60°; negating the set simply translates it by minus the sum of all three. Therefore, to certify that every input direction has a good translate, it suffices to sort the 16 starts of the two signed bands translated by these offsets and check that every cyclic start gap is strictly smaller than the band width. The replay compares exact slopes of complex products in the 60° sector, not rounded angles.

For a<900 the parity hypothesis forces 4·53641 to divide Q. There are 288 candidate (a,Q) pairs in the closed band. Of them 97 have a same-parity norm representation, and every one has a distinct nonzero quartet. The small-center loop does not demand that this quartet itself hit the narrowed arc.

```js
const mul=([a,b],[c,d])=>[a*c-3n*b*d,a*d+b*c];
const rot=([a,b])=>[a-3n*b,a+b];
const norm=z=>{while(!(z[0]>0n&&z[1]>=0n&&z[1]<z[0]))z=rot(z);return z};
let P=[[1n,0n]];
for(const z of [[5n,1n],[17n,3n],[19n,3n]])P.push(...P.map(w=>mul(w,mul(z,z))));
const L=[5000n,289n],H=[200n,21n],D=mul(H,[L[0],-L[1]]);
let S=P.flatMap(z=>[norm(mul(z,L)),norm(mul(z,[H[0],-H[1]]))]);
S.sort(([a,b],[c,d])=>b*c<a*d?-1:b*c>a*d?1:0); S.push(rot(S[0]));
for(let i=0;i<16;i++){
 const [a,b]=S[i],[c,d]=S[i+1],cross=a*d-b*c,dot=a*c+3n*b*d;
 if(!(cross>0n&&dot>0n&&D[0]*cross<D[1]*dot))throw Error("arc "+i);
}
const a0=900n, xDen=4n*(200n**2n+3n*21n**2n), yDen=200n**2n+3n*21n**2n;
if(!(109n*5000n**2n*a0*a0<12n*(5000n**2n+3n*289n**2n)*(3n*a0-1n)**2n))throw Error("y margin");
if(!(109n*3n*21n**2n*200n**2n<187n**2n*xDen && 9n*200n**2n*20n**2n>59n**2n*yDen))throw Error("separation");
const M=7*79*97;
let represented=0, tested=0;
for(let a=1;a<900;a++)for(let q=4*M*Math.ceil(27*a*a/(4*M));q*4<=109*a*a;q+=4*M){
 let rep=false, ok=false;
 for(let x=0;x*x<=q;x++){
  const delta=q-x*x;
  if(delta%3)continue;
  let y=Math.floor(Math.sqrt(delta/3));
  while(3*y*y>delta)y--;
  while(3*(y+1)**2<=delta)y++;
  if(3*y*y!==delta||x%2!==y%2)continue;
  rep=true;
  const ix=[a-x,a+x,3*a-y,3*a+y];
  if(Math.min(...ix)>=2&&new Set(ix).size===4){ok=true;break;}
 }
 if(rep&&!ok)throw Error("small "+a+" "+q);
 tested++; represented+=rep;
}
if(tested!==288||represented!==97)throw Error("census");
```

This is a named-observation upgrade of the two-hit method: exclude the offending collision from the definition of the arc before counting hits. The short-band cover is analogous to choosing a safe collar before torus gluing; the actual theorem is the exact interval and finite check above. No prescribed global Pollock target is claimed to enter this chart.
