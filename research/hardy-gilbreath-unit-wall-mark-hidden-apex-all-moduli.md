# A permanent unit on the hidden Gilbreath wall

Extend the [nonlinear zero-insertion obstruction](https://github.com/eliottcassidy2000/math/blob/96ad7679b37cf0d08e41ef25e0a4f092ab829db7/research/fermat-gilbreath-dyadic-nonlinear-zero-insertion-deck-height.md). The two tapes can share every row modulo **any** prescribed m≥2 (including odd moduli), have a nonzero unit at the leading position of **every row**, and still have different integer apices and different integer height bounds on that very wall. This is an artificial-tape obstruction, not a prime-2 counterexample.

Take bases A=(0,2,0,3,0,0) and B=(0,3,0,2,0,0). They share their ordered bigram deck and endpoints. Their left columns are
```
A: 0,2,0,1,0,2
B: 0,3,0,1,0,1
```
with the same zero/nonzero pattern, and different final values. For a power of two L≥2, let U_L denote zero insertion with spacing L. Choose any unit h with 1≤h<m. Build the two positive tapes with **one extra leading marker**
```
(m+h, m+m U_L(A)) and (m+h, m+m U_L(B)).
```
Their length is 5L+2 and the whole alphabet is bounded by 4m independently of L.

The subtriangle right of the leading wall is exactly the triangle of the unmarked tape, so every such entry is divisible by m. Its leftmost entry, at times Lt through L(t+1)−1, equals the corresponding coarse left entry scaled by m (apart from the common initial top shift). This is the endpoint case of the dyadic dilation law.

After the first step the new leading marker is h, just as the recurrence |h−0| predicts if the common top shift is removed. As each later coarse endpoint stays at u for a block of L steps, the marker iterates f_u(v)=|v−u|. For u=0 it stays h; for positive u≥m it alternates h,u−h and returns to h because L is even. Thus the two markers are congruent at every height: their residues alternate exactly when the same coarse support bit is on. They remain units, with every other cell zero modulo m. At the final capstone a *single* update uses u=2m or m, so the integer apices are 2m−h and m−h. The first wall never exceeds 2m, but the second does, when its 3m block reflects the marker to 3m−h. This last distinction is a first-wall height difference, not merely an interior discrepancy.

For k≤L+1 the underlying padded tapes share their ordered k-decks with both (k−1)-ends pinned: a window sees at most one old site, except for old neighbors at the endpoints of length L+1. The single new window at the marker also agrees since the following L entries agree. At k=L+2 the unique marker window reaches the two different second old sites and distinguishes the tapes. The unit therefore repairs neither integer wall recovery nor the linear-width deck blind spot. This is a named-boundary analogue of the [Petersen graph repair tests](https://github.com/eliottcassidy2000/math/blob/b649aaa66099779a7954438293d84d63f384e8ab/research/hardy-petersen-minimal-planar-deletion-sets-and-reliability.md): a local register can remain present at the boundary while a global decision still needs other information.

## Replay

```js
const A=[0,2,0,3,0,0], B=[0,3,0,2,0,0];
function U(a,L){const b=Array(L*(a.length-1)+1).fill(0);a.forEach((x,j)=>b[L*j]=x);return b;}
function tri(a){const R=[a];while(a.length>1){a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));R.push(a);}return R;}
function deck(a,k){const b=[];for(let j=0;j+k<=a.length;j++)b.push(a.slice(j,j+k).join(","));return [a.slice(0,k-1).join(","),k>1?a.slice(-k+1).join(","):"",b.sort().join(";")].join("|");}
const gcd=(a,b)=>b?gcd(b,a%b):a;
let cells=0;
for(let m of [2,3,4,5,7,8,9,12,25,32])for(let h=1;h<m;h++)if(gcd(h,m)===1)for(let L of [2,4,8,16,32]){
 const p=[A,B].map(a=>[m+h,...U(a,L).map(x=>m+m*x)]);
 for(let k=1;k<=L+1;k++)if(deck(p[0],k)!==deck(p[1],k))throw Error("deck");
 if(deck(p[0],L+2)===deck(p[1],L+2))throw Error("deck separation");
 const [x,y]=p.map(tri);
 if(x.at(-1)[0]!==2*m-h||y.at(-1)[0]!==m-h)throw Error("apex");
 if(Math.max(...x.map(a=>a[0]))>2*m||Math.max(...y.map(a=>a[0]))<=2*m)throw Error("wall");
 for(let i=0;i<x.length;i++){
  if(gcd(x[i][0],m)!==1||x[i].slice(1).some(v=>v%m))throw Error("marked support");
  for(let j=0;j<x[i].length;j++){if((x[i][j]-y[i][j])%m)throw Error("trace");cells++;}
 }
}
console.log({cells});
```
