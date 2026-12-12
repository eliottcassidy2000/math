# Three-way CRT seams: no four-fold fibers, and an exact wrap census

Use [Hadamard's cyclic precedence construction](https://github.com/eliottcassidy2000/math/commit/6578c4d4fc1e8a39d2625693242f3a813eb6b12d) in direct-product coordinates:

    (x,y,z) ↦ ( (x+y) mod a, (y+z) mod b, (z+x) mod c ),
    0≤x<a, 0≤y<b, 0≤z<c.

Assume a is odd and a≤min(b,c). The CRT interpretation needs pairwise coprime radices, but the fiber result does not. Proper coordinate projections are uniform: for two observed coordinates, fixing the omitted traversal's starting digit makes the next two digits uniquely determined in cyclic order. This precise nonuniformity is invisible to every pair check.

**No fiber has more than three points.** The cap is sharp, e.g. (3,5,19) has two triple fibers. There is an exact O(ab) modular-arithmetic census of all fiber sizes, independent of how large c is; for fixed a,b it is affine in c on each residue class mod b.

## 1. Why the fourth lift is impossible

Fix the last two output coordinates (s,t). A candidate x uniquely determines z=[t−x]_c and y=[s−z]_b. As x runs through 0,…,a−1 the z-lift has at most one wrap. Within each resulting segment y increases by one modulo b and can wrap at most once. Each piece without either wrap gives a distinct first-output sequence of step two mod a, with no repetition inside the piece.

Suppose four lifts of a specified first output existed. They would have to use both pieces in each z-segment. In one z-segment let x'<x be the two indices on opposite sides of its y-wrap. Their actual y difference is x−x'−b, so equality of first outputs implies x−x'=ell=[2^{-1}b]_a. If ell=0 there can be no such repeat; otherwise x−x'≥1 and <a selects that representative. The later point has y in [0,ell−1], since the earlier point precedes the wrap.

Let x_L,x_R be the later points from the left and right z-segments. Because the earlier right point x_R−ell must still be in the right segment, x_R−x_L≥ell+1. Because x_L≥ell and x_R≤a−1, their difference is at most a−1−ell. But equality of first outputs requires this difference to equal y_L−y_R mod a, whose representative lies in the bottom or top ell−1 positions, outside the possible interval. Contradiction. It is the relative locations of the two wraps that obstruct a fourth lift, not a local rank bound.

## 2. Remove an entire large-axis bulk

Write v=[s−t]_b. With L=t+1 when t<a−1 and L=a otherwise, the seed formula is y=[v+x−c·1_(x≥L)]_b. For each mixed row L=1,…,a−1 only c mod b matters. For a fixed L and v there are at most four wrap-free pieces; after multiplying the first output by 2^{-1} mod a, each piece is a cyclic interval. Sweeping at most eight interval ends gives all multiplicities without listing a sites. This is the O(ab) correction term.

The c−a+1 no-z-wrap rows are all identical as v varies. Put ell=[2^{-1}b]_a. For each pair of x-indices at distance ell, the y-wrap point can be in exactly ell positions between them. There are a−ell such pairs. Hence the vector of no-z-wrap histogram counts, per one row of t and all b choices of v, in order holes/singletons/doubles/triples, is exactly

    (ell(a−ell), ab−2ell(a−ell), ell(a−ell), 0).

Multiplying by c−a+1 and adding the bounded mixed part proves the residue-affine law. In particular the entire set of triple fibers is a seam effect; it never grows when c is increased by b at fixed a,b.

## 3. The 3-axis specialization

For a=3 and b not divisible by 3 the closed census is especially short. For u∈{1,2}, put h_u=[u−c]_b. Count unordered pairs of lifts separately by x-gap u. When z does not wrap, its change is −u, so y must wrap and contribute y-change u−b; this gives (c−u)u pairs for a given starting x exactly when b≡2u mod 3. When z wraps there are u choices in t, and the y-change is h_u on b−h_u choices or h_u−b on h_u choices. Keep each case exactly when u plus that y-change vanishes mod 3. Multiply each subtotal by 3−u possible starting x and add to obtain P, the total number of unordered pairs of lifts.

A triple must use x=0,1,2, and there can be only one z-wrap. At the ordinary step, y must go from b−1 to 0, requiring b≡2 mod 3. Either the first or the second step is the z-wrap. In either case y increases without its own wrap by h_1 there, requiring h_1≡2 mod 3. Conversely those conditions give exactly one triple for each of t=0 and t=1. Thus T=2 if both conditions hold and T=0 otherwise. The histogram is

    (P−T, 3bc−2P+3T, P−3T, T).

For (3,5,7) this gives (20,65,20,0); at (3,5,19) it gives (46,195,42,2). Hold b fixed and increase c along a residue class modulo b: the number of holes and double fibers both gain exactly two per extra unit of c, whereas the triple count is constant.

Three archive routes: the Gilbreath digit machine (retain carry locations), the lonely-runner common-column test (uniform pair projections do not certify a joint row), and the Ferrers 55+34 split (remove the long homogeneous bulk and solve only the marked seam). The cap is for these unit-sum triangular constraints, not arbitrary cyclic coefficients or a global descent construction.

## Replay (JavaScript)

```js
const mod=(x,m)=>((x%m)+m)%m;
function chart(a,b,c){
 const inv2=(a+1)/2,ell=mod(inv2*mod(b,a),a),slope=ell*(a-ell);
 let H=[(c-a+1)*slope,(c-a+1)*(a*b-2*slope),(c-a+1)*slope,0];
 for(let L=1;L<a;L++)for(let v=0;v<b;v++){
  let e=new Map([[0,0],[a,0]]);
  function change(i,z){e.set(i,(e.get(i)??0)+z);}
  function arc(x,n){let y=x+n;if(y<=a){change(x,1);change(y,-1);}
   else{change(x,1);change(a,-1);change(0,1);change(y-a,-1);}}
  for(let [i,j,z] of [[0,L,0],[L,a,c]]){
   while(i<j){let y=mod(v+i-z,b),h=Math.min(j-i,b-y);arc(mod(i+y,a)*inv2%a,h);i+=h;}
  }
  let at=0,d=0;for(let [x,z] of [...e].sort((x,y)=>x[0]-y[0])){H[d]+=x-at;d+=z;at=x;}
 }
 return H;
}
function three(b,c){
 let P=0;for(let u of [1,2]){let h=mod(u-c,b);
   P+=(3-u)*((c-u)*u*+(b%3===2*u%3)+u*((b-h)*+((u+h)%3===0)+h*+(mod(u+h-b,3)===0)));
 }
 let T=2*+(b%3===2&&mod(1-c,b)%3===2);
 return [P-T,3*b*c-2*P+3*T,P-3*T,T];
}
function direct(a,b,c){
 let F=new Uint16Array(a*b*c);
 for(let x=0;x<a;x++)for(let y=0;y<b;y++)for(let z=0;z<c;z++)
  F[((x+y)%a)*b*c+((y+z)%b)*c+(z+x)%c]++;
 let H=[0,0,0,0];for(let z of F){if(z>3)throw Error("four lifts");H[z]++;}return H;
}
let checks=0;
for(let a of [3,5,7,9,11])for(let b=a;b<22;b++)for(let c=a;c<25;c++){
 let h=chart(a,b,c),q=direct(a,b,c);
 if(h.join()!==q.join())throw Error([a,b,c,h,q]);
 if(a===3&&b%3&&three(b,c).join()!==q.join())throw Error("three formula");
 checks++;
}
if(checks!==1390)throw Error(checks);
```
