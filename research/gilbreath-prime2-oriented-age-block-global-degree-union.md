# The oriented age blocks share one global leading-degree envelope

The [nine-rank cap per occupied age block](https://github.com/eliottcassidy2000/math/blob/3b8ef5e1b79934a3fc691a7503f566e032c0533a/research/gilbreath-prime2-occupied-age-block-three-view-veto.md) treats each block independently. The same endpoint orientation permits a **single nondecreasing, unit-Lipschitz origin envelope across all occupied blocks, including skipped blocks**. The upper bound becomes three times the number of covered *degree coordinates*, not nine times the number of occupied blocks.

Let d_1<…<d_B be the occupied high degree blocks (after the shared cut). Under the [revised 15,480-rank budget](https://github.com/eliottcassidy2000/math/blob/6f2ccd0b00d684b9f41117a57ace82bb44f87108/research/gilbreath-prime2-one-ordinary-atom-per-even-toll.md), the original unmerged endpoints necessarily obey
```
| union_i {d_i−2,d_i−1,d_i} | >= 5160,
equivalently 3 + sum_(i=2)^B min(3,d_i−d_(i−1)) >= 5160.
```
Thus B≥1720 as before, but adjoining blocks cannot both collect three fresh directions. If the occupied blocks form C consecutive runs, B+2C≥5160. In particular one consecutive run needs at least 5158 blocks. These statements concern possible prime failures under the existing anchor and cap, not an exclusion.

## From oriented physical endpoints to one envelope

Before dividing by Q, an oriented endpoint at degree D has origin c=b_D+e_D where b_D rises by zero or one per fine degree and |e_D|≤1. Use the exact sign rule from the age-block note: if every intervening step is left, then the first endpoint cannot have e=−1. For an end endpoint its outgoing step gives e=+1; for a start endpoint its next left step gives e≥0 (the interval here contains at least Q consecutive fine degrees, so this next step is included).

Across the fine interval of (b+1)Q degrees spanning high blocks d and d+b, the origin spread is at most (b+1)Q: the only way to exceed it is to take the first and last possible degrees, with offsets −1 and +1, and make every step left. This is forbidden by the start sign. Consequently the origin quotients across this interval span at most b+1. This is the one-block argument with its full interval length retained. Also for chronological endpoint degrees D<D' we have c(D')≥c(D)−2, so at most one origin quotient can be lost backward.

Write m_i,M_i for the least and greatest origin quotient at block d_i. We seek bases s_i with all its origins inside {s_i,s_i+1}. Set L_i=M_i−1 and U_i=m_i. The preceding bounds imply for i≤j
```
L_i <= U_j,     L_j <= U_i + d_j - d_i.
```
An explicit common choice is
```
s_i = max_j ( L_j - max(d_j-d_i,0) ).
```
It lies in [L_i,U_i] by the displayed conditions. Every function in the maximum is nondecreasing and 1-Lipschitz in d_i, and those properties survive a maximum. In particular 0≤s_j−s_i≤d_j−d_i for i≤j. No phase is reselected independently at any read.

## Exact rank of the envelope

In a common uncropped Laurent chart take
```
E(s,d) = x^(d-s-2) (1+x)^s P_2,
```
where P_2 is the polynomial space of degree at most two. This contains both ordinary borrow rows of both origins s,s+1, by Pascal. Its possible leading degrees at infinity are d−2,d−1,d. For the next block with shift a=s'−s and depth gap b=d'−d, the ratio of common factors is x^(b−a)(1+x)^a, a polynomial of degree b. Hence the overlap of the two spaces has dimension max(0,3−b). The next block also contributes at least min(3,b) new directions: these are its named rows with leading degree greater than d, so they are independent of all earlier blocks. Adjacent overlap gives the matching upper bound. Inducting proves the exact degree-union count for the envelope in every bank. Cropping, phase selection, and cancellation only reduce its contribution. Multiply by three for the three physical views.

The Gaussian rank check below also tests the explicit common-envelope selector. Unlike pricing separate contiguous runs, the exact union formula remembers overlap across gaps of two. The actual-prime supply of admissible occupied blocks is still open.

```js
const lp=x=>Math.max(0,x);
function inter(b,a,l,k){const v=b-a+l-k;return Math.max(0,1+Math.min(l-lp(v)-lp(a),k-lp(-v)-lp(-a)))}
function rank(A){
 const P=new Map();
 for(let x of A)while(x){const u=x&-x;if(P.has(u))x^=P.get(u);else{P.set(u,x);break}}
 return P.size;
}
function poly(d,s,l,L=32){
 let z=0n;for(let i=s;;i=(i-1)&s){z|=1n<<BigInt(L+d-s-l+i);if(!i)break}
 return Array.from({length:l+1},(_,i)=>z<<BigInt(i));
}
let t=0;
for(let b=1;b<=7;b++)for(let a=-1;a<=b+1;a++)for(let l=1;l<=2;l++)for(let k=1;k<=2;k++){
 const x=poly(0,12,l),y=poly(b,12+a,k),d=l+k+2-rank([...x,...y]);
 if(d!==inter(b,a,l,k))throw Error("intersection");t++;
}
let z=25100;const R=n=>{z=(Math.imul(z,1664525)+1013904223)>>>0;return(z>>>9)%n}
for(let j=0;j<2000;j++){
 let A=[],B=new Set(),d=0,s=0;
 for(let i=0;i<10;i++){
  const b=1+R(4);d+=b;s+=R(b+1);A.push(...poly(d,s,2));
  for(let h=0;h<=2;h++)B.add(d-h);
 }
 if(rank(A)!==B.size)throw Error("leading degree envelope");
}
console.log(t);
function bases(D,V){
 const lo=V.map(S=>Math.max(...S)-1),hi=V.map(S=>Math.min(...S));
 return D.map(d=>Math.max(...D.map((z,j)=>lo[j]-Math.max(0,z-d))));
}
for(let j=0;j<1000;j++){
 let D=[],V=[],d=0,s=0;
 for(let i=0;i<10;i++){const b=1+R(5);d+=b;s+=R(b+1);D.push(d);V.push([[s],[s+1],[s,s+1]][R(3)]);}
 const A=bases(D,V);
 for(let i=0;i<D.length;i++){
   if(V[i].some(y=>y<A[i]||y>A[i]+1)||i&&(A[i]<A[i-1]||A[i]-A[i-1]>D[i]-D[i-1]))throw Error("envelope");
 }
}
```
