# The cubic tensor mark can miss an actual prime trade

The [integral three-shadow calculation](https://github.com/eliottcassidy2000/math/blob/9a5ff6117bf383d8d777ddf667b5f64633204574/research/hadamard-gilbreath-three-shadow-integral-trades.md) detects a single six-cell switch with a cubic moment. Multiple switches can cancel **every** cubic moment and still change the literal binary output, even on genuine consecutive primes.

## Exact example

Use index i=0,…,5 and normalized row levels a_i, with column b_i=i−a_i. Adding one to each column coordinate puts this in the nonnegative rectangle [0,4]×[0,3]. Keeping the unshifted labels for ease of review:
```
a = 0 2 1 3 2 4, b =  0 -1 1 0 2 1
P = 373951 373963 373969 373981 373987 373999
half-gaps: 6 3 6 3 6  ->  3 3 3 3  ->  0 0 0

a = 1 0 2 2 4 3, b = -1  1 0 1 0 2
P = 1929563 1929569 1929581 1929589 1929601 1929607
half-gaps: 3 6 4 6 3  ->  3 2 2 3  ->  1 0 1
```
All six indexed diagonals have mass one; the sorted row levels and sorted column levels agree. Both windows obey half-gap 4+a_{i+1}−a_i. Trial division of every integer between each pair of endpoints certifies consecutiveness (replay below). For the original b labels the two mixed cubic moments (binom(a,2)b, a binom(b,2)) are (7,4) for both. Their remaining moments up to total degree three agree because the shadows agree and those cubic mixed moments are the only new ones. The quartic mark binom(a,2)binom(b,2) changes from 2 to 3, and its difference is unchanged by shifting b to b+1.

## Sharp moment hierarchy for general boards

For a k×l integer board (k,l≥3), the three-shadow trade polynomial is FQ with F=(x−1)(y−1)(x−y), deg_x Q≤k−3 and deg_y Q≤l−3. In local coordinates X=x−1,Y=y−1, the binomial-moment table is precisely the Taylor coefficient table of FQ. The factor F=XY(X−Y) is homogeneous of degree three, and multiplication by it on each homogeneous layer is injective over the integers. Thus retaining moments through degree D kills exactly the Q coefficients of total degree at most D−3. The remaining blind rank is the number of (u,v) with 0≤u≤k−3, 0≤v≤l−3, and u+v>D−3. In particular degree k+l−3 is sufficient and sharp for general integer boards: the top monomial Q=X^(k−3)Y^(l−3) survives every lower degree. Its positive and negative parts are two nonnegative boards, but need not have one cell per diagonal or admit prime realization. The six-prime pair above supplies a genuinely prime instance of failure at degree three, not a general sharpness claim for prime boards.

```js
const A=[373951,373963,373969,373981,373987,373999];
const B=[1929563,1929569,1929581,1929589,1929601,1929607];
function prime(x){
  if(x<2) return false;
  for(let d=2;d*d<=x;d++) if(x%d===0) return false;
  return true;
}
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const bin=(x,d)=>d===0?1:bin(x-1,d-1)*x/d;
function read(p){
  if(!eq(p,Array.from({length:p.at(-1)-p[0]+1},(_,i)=>p[0]+i).filter(prime))) throw Error("adjacency");
  let a=p.map((x,i)=>(x-p[0])/2-4*i);
  a=a.map(x=>x-Math.min(...a));
  const b=a.map((x,i)=>i-x), m=(r,s)=>a.reduce((v,x,i)=>v+bin(x,r)*bin(b[i],s),0);
  let q=p.map(x=>(x-p[0])/2);
  for(let i=0;i<3;i++) q=q.slice(1).map((x,j)=>Math.abs(x-q[j]));
  return {a,b,m,q};
}
const U=read(A),V=read(B), sorted=x=>[...x].sort((a,b)=>a-b);
if(!eq(sorted(U.a),sorted(V.a))||!eq(sorted(U.b),sorted(V.b))) throw Error("shadows");
for(let d=0;d<=3;d++) for(let r=0;r<=d;r++)
  if(U.m(r,d-r)!==V.m(r,d-r)) throw Error("moments");
if(!eq(U.q,[0,0,0])||!eq(V.q,[1,0,1])||V.m(2,2)-U.m(2,2)!==1) throw Error("target");
```
