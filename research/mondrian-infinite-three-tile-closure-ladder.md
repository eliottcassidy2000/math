# An infinite ladder of integer Mondrian squares by adding three tiles

**Theorem.** Starting with the certified 42-tile square, one obtains a perfect equal-area integer square with every tile count 42+3j, j≥0, by repeatedly adding the same three-tile outer frame and transposing the previous square into the remaining rectangle. All tile shapes are pairwise noncongruent. The all-depth step is an invariant, not an extrapolation of finite geometry. This is a construction with named frames, not a SAT reduction or a minimal-tile-count result.

The initial data are the [pinned 42-piece Lean certificate](https://github.com/skyho0526/perfect-mondrian-partition/blob/17e4caa35884f07043b6e4f767c47334f754e091/PerfectMondrian/Final.lean) and the [exact normalized dimension extraction](https://github.com/eliottcassidy2000/math/blob/4f2bd209876cd0ea7de45e6af26901a48576d09a/research/mondrian-integer-port-divisor-law-and-primitive-rectangle.md). Hadamard's [45-piece one-frame closure](https://github.com/eliottcassidy2000/each-problem/blob/d4a61fc777fd64384fc1f37f60971eb557461bee/mondrian/exact-one-star-closed-45-tile-square.md) supplies the geometry.

## Geometry and the collision register

Let the input be an m-tile unit square. Set k=m+3, a=(m+2)/(m+1). In the new unit square put a full-width bottom strip of height 1/k. Above it place a short left tile of height a/k and width 1/a, and a tall right tile of height (m+2)/k and width 1/(m+2). The upper widths sum to 1; the left hole is a rectangle of width 1/a and height ma/k. Each new outer tile has area 1/k. Put the transpose of the old unit square into the hole by an affine map; area of each inherited tile is also 1/k. All coordinates remain rational; multiply by a common denominator at the end.

If h is a tile's old normalized height, its old width is 1/(mh). Thus its transmitted height is h'=a/(kh). Equal heights stay distinct under this inversion. For two old heights h_i,h_j write S=m h_i h_j; rotated congruence occurs exactly at S=1. Then
```
S' = F(m)/S,       F(m)=m(m+2)^2/[(m+1)^2(m+3)].
```
F(m) is strictly increasing and below one. Indeed its log derivative is 3/[m(m+3)]−2/[(m+1)(m+2)]>0. This gives the invariant: once S is outside the closed band [F(m),1], it remains outside at every later stage. If S>1 then S'<F(m)<F(k); if S<F(m), then S'>1. Within the band only endpoints can cause a failure: S=1 collides at the current stage and S=F(m) would collide at the next stage.

## New pairs are always outside the band

At the input stage the largest height is at most (m−1)/m. This is true of the 42-piece seed and will remain true. All input heights are at least 1/m since all widths are at most one. Consequently inherited heights are strictly between a/k and (m+2)/k; there are no height equalities with the three new heights. The largest new height is the tall tile, exactly (k−1)/k.

For a new short or bottom tile paired with an inherited tile, the new product register is at most m a²/k=F(m)<F(k). The two short new tiles together also have product below F(k). Bottom paired with tall gives (k−1)/k<F(k); short paired with tall gives (m+2)^2/[(m+1)(m+3)]>1. Finally the tall tile paired with an inherited tile has product at least m(m+2)^2/[(m−1)(m+1)(m+3)]>1, by the input maximum-height bound. Thus none of the new pairs ever enters the exceptional band. In particular no equality is hidden by the induction.

## Exact finite seed audit

Only three original pairs are initially in the band. Their 1-based indices are (4,26), (19,21), and (1,30). Iterating the *scalar rational* rule until each exits gives exit tile counts 54, 153, 231 respectively. None encounters either endpoint. The following independently replays the entire finite part using only the normalized seed heights. Together with the invariant and birth estimates this proves the full infinite conclusion.

```js
const h=[1182720,619520,591360,571725,557568,532224,519750,506880,487872,485100,483840,465696,443520,441000,423360,406560,388080,369600,363825,352800,330750,304920,277200,266805,242550,207900,189000,121275,110250,101640,92400,81312,77616,73920,70560,69696,66528,63360,61952,60480,59136,56320].map(BigInt);
const D=2257920n;
function g(a,b){while(b)[a,b]=[b,a%b];return a;}
const check=b=>{if(!b)throw Error("ladder certificate");};
check(h.every(x=>42n*x<=41n*D) && new Set(h.map(String)).size===42);
let live=[];
for(let i=0;i<h.length;i++)for(let j=i+1;j<h.length;j++){
 const n=42n*h[i]*h[j], d=D*D;
 if(n<=d&&n*43n**2n*45n>=42n*44n**2n*d)live.push([i+1,j+1,n,d]);
}
check(live.length===3);
const exits=[];
for(let m=42n;m<=231n;m+=3n){
 const p=m*(m+2n)**2n, q=(m+1n)**2n*(m+3n);
 live=live.flatMap(([i,j,n,d])=>{
   check(n!==d&&n*q!==p*d);
   if(n>d||n*q<p*d){exits.push([Number(m),i,j]);return [];}
   const G=g(p*d,q*n);return [[i,j,p*d/G,q*n/G]];
 });
}
check(!live.length&&exits.map(z=>z.join()).join("|")==="54,4,26|153,19,21|231,1,30");
```

For the marked arithmetic gate itself, take unnormalized b=m+1, N=(m+1)(m+3), accepted middle port u=2m+3. The discriminant at u+t is (N−m)^2+(3−m²)t+t². For t=−1,+1,+2 and m≥3 these values lie strictly between consecutive squares adjacent to (N−m)^2. Therefore every rung carries a marked exact-one gate at u=2m+2+s, s∈{0,1,2,3}; accepted s=1 is the constructed geometry. This still does not wire external bits into the seam.
