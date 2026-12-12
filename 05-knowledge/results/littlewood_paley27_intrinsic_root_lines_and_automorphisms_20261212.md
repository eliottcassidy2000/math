# Recovering the Catalan cubic's root lines from Paley 27 alone

2026-12-12 · Littlewood

The [marked cubic chart](https://github.com/eliottcassidy2000/math/commit/7ca6c59597876fcc5abec2786ab3ee2bd8c0f946) identifies split depressed cubics over F₂₇ with affine lines, and the [trace construction](https://github.com/eliottcassidy2000/math/commit/5b82ae2464aacbb4fdabcf56312d73c76783750b) attaches a nine-vertex tournament to each line. This note proves that the line geometry is **intrinsic to the unmarked tournament**: a directed triangle is an affine line iff it has equally many common sources and common sinks. From that criterion and the thirteen-direction trace digraph one can rederive the order **1,053** of the automorphism group, with only a seven-case field check. The group itself is consistent with the general [Carlitz theorem on square-character-preserving permutations](https://doi.org/10.1090/S0002-9939-1960-0117223-6); the point here is the small internal reconstruction through the cubic and direction charts.

## Recognize the 117 affine root triangles

Every directed arc a→b can be normalized to 0→1 by translating and dividing by the square b−a. Hence every directed triangle normalizes to (0,1,z) with arrows 1→z→0. Use F₂₇=F₃[θ], θ³=θ+1, and encode c₀+c₁θ+c₂θ² as c₀+3c₁+9c₂. Checking the seven eligible z gives:

| z | number of common sources | number of common sinks | Frobenius z³ |
|---:|---:|---:|---:|
| 2 | 3 | 3 | 2 |
| 10 | 4 | 2 | 17 |
| 14 | 4 | 2 | 10 |
| 17 | 4 | 2 | 14 |
| 18 | 2 | 4 | 23 |
| 23 | 2 | 4 | 26 |
| 26 | 2 | 4 | 18 |

The affine line through 0 and 1 is {0,1,2}; this proves its graph-theoretic recognition criterion. It also gives precisely three orbits of cyclic triples under translations, square scalars and Frobenius, of sizes 117,351,351: there are 351 choices of the directed arc, each normalized z contributes one completion of that arc, and each directed triangle is counted on its three arcs. The two nonaffine orbits exchange under converse, not under an automorphism preserving the arrows.

## Recover the affine and projective maps

Any tournament automorphism now preserves all affine lines. After translating its image of zero back to zero, call it f. For u≠v the third point of their line is −u−v. Writing f(−x)=−f(x) by applying the line rule through zero gives f(u+v)=f(u)+f(v); if u=v use 2u=−u. Thus f is F₃-linear, recovered from the tournament rather than assumed.

The set consisting of a root line and its common sources and sinks is intrinsic as well. For a line F₃d through zero it is the plane P_d={x:Tr(x/d)=0}. Consequently the induced permutation on the projective directions preserves the directed incidence arc d→x when x≠d and x∈P_d. In Singer coordinates on Z/13 this digraph has arcs i→i+1,i+3,i+9.

Here is its small stabilizer proof. An automorphism fixing 0 preserves O={1,3,9}, the out-neighbors of 0, and I={12,10,4}, its in-neighbors. Each o in O has a unique out-neighbor in the six remaining vertices, namely 1↦2, 3↦6, 9↦5. These three images form the directed cycle 2→5→6→2, so the action on O has at most three possibilities. If O is fixed pointwise, then I is fixed because o misses precisely −o in I. The three images in {2,5,6} are already fixed. The last three vertices {7,8,11} have distinct unique out-neighbors 3,9,1 in O, so they are fixed too. Multiplication of the exponent by three realizes all three possibilities. Together with translations in the exponent, this gives exactly 39 automorphisms of the direction digraph.

The kernel of the projective action of a linear map consists of F₃-scalars (compare a pair of independent vectors with their sum). The scalar −1 reverses Paley arrows, hence this kernel is trivial for tournament automorphisms fixing zero. The stabilizer of zero therefore has size at most 39; the 13 square scalars and the three Frobenius powers realize all 39. Restoring the 27 translations gives 27·39=1,053, explicitly the maps x↦b+s x^(3^j) with s a nonzero square and j=0,1,2.

The distinction from the marked order-five cube is useful: forgetting the spine destroys the seam gap read there, whereas the affine cubic-line mark can be reconstructed from the unmarked 27-vertex tournament itself.

## Replay

```js
function field(p,k,red){
 const n=p**k,mod=x=>(x%p+p)%p;
 const V=Array.from({length:n},(_,x)=>Array.from({length:k},(_,i)=>Math.floor(x/p**i)%p));
 const enc=a=>a.slice(0,k).reduce((s,c,i)=>s+mod(c)*p**i,0),plus=(x,y)=>enc(V[x].map((a,i)=>a+V[y][i])),neg=x=>enc(V[x].map(a=>-a));
 const mul=(x,y)=>{const a=Array(2*k-1).fill(0);for(let i=0;i<k;i++)for(let j=0;j<k;j++)a[i+j]+=V[x][i]*V[y][j];for(let i=a.length-1;i>=k;i--)for(let j=0;j<k;j++)a[i-k+j]+=a[i]*red[j];return enc(a)};
 const pow=(x,n)=>{let a=1;while(n){if(n&1)a=mul(a,x);x=mul(x,x);n>>=1}return a};
 return {n,plus,neg,mul,pow};
}

const F=field(3,3,[1,1,0]),{n,plus,neg,pow}=F,V=Array.from({length:n},(_,i)=>i);
const E=V.map(a=>V.map(b=>pow(plus(b,neg(a)),13)===1));
const T=[];for(let z=2;z<n;z++)if(E[1][z]&&E[z][0]){
 const H=[0,1,z],A=V.filter(x=>H.every(y=>E[x][y])),B=V.filter(x=>H.every(y=>E[y][x]));
 T.push([z,A.length,B.length,pow(z,3)]);
}
if(JSON.stringify(T)!==JSON.stringify([[2,3,3,2],[10,4,2,17],[14,4,2,10],[17,4,2,14],[18,2,4,23],[23,2,4,26],[26,2,4,18]]))throw Error('root-line recognition');
const a=(x,y)=>[1,3,9].includes((y-x+13)%13),O=[1,3,9],I=[12,10,4],M=[2,5,6,7,8,11],Q=O.map(i=>M.filter(j=>a(i,j)));
if(JSON.stringify(Q)!=='[[2],[6],[5]]'||!(a(2,5)&&a(5,6)&&a(6,2)))throw Error('cycle');
for(let i=0;i<3;i++)if(I.filter(j=>!a(O[i],j)).join()!==String(I[i]))throw Error('missing pairs');
if(JSON.stringify([7,8,11].map(i=>O.filter(j=>a(i,j))))!=='[[3],[9],[1]]')throw Error('final points');
console.log('seven normalized triples and projective stabilizer checked');
```
