# Shortened projective and hyperoval banks for even-field star erasures

Let the star color palette be F_q, with q an even prime power and q≥4. For n≥2 old labels, the exact fixed budget to recover the forced spectral divisor after **two missing reports** is
```
n+r,    r = min { j : n+j ≤ (q^j−1)/(q−1) }.
```
There is no even-order exception of the kind in [the binary theorem](https://github.com/eliottcassidy2000/math/commit/435a8f03ceee564eca7c138f48df49c61334b86d). At three erasures the Singleton budget n+3 is exact through n=q−1, except q=4,n=2, where six are needed. For n≥q, at least n+4 are necessary at three erasures; no exact claim is made there. The same margins suffice for one wrong report, or one wrong report plus one missing report, respectively, under valuation trimming.

## Why a code containing the constant word works in both parities

Use [the even-field bad-hyperplane classification](https://github.com/eliottcassidy2000/math/commit/0d6cfafeeddc4bf7c2bdbf30ca45359513fba097c). Surviving e erasures means every physically bad hyperplane misses at least e+1 slots. In either parity these tests contain all nonzero homogeneous evaluation words on an n-dimensional parameter space: in odd order they are the linear forms on the stars, and in even order they are the affine forms on the quotient by the all-ones direction, homogenized. Thus any successful bank yields a length-N dimension-n code with distance at least e+1. In codimension r its parity-check columns must be nonzero and nonproportional for distance 3, the projective version of the [single-error sphere bound](https://doi.org/10.1002/j.1538-7305.1950.tb00463.x). There are at most (q^r−1)/(q−1) such directions.

Conversely, take a dimension-n code of distance d containing the constant word 1. In even order, choose a generator basis ending in 1 and use the other n−1 entries in each column as the projected star. Every bad affine form gives a nonzero codeword. In odd order, pick a nonzero w₀ orthogonal to the all-ones direction of the old labels. Choose the linear isomorphism from normals w to codewords to send w₀ to the constant word 1, and use the corresponding generator columns as stars. Then the whole bank lies in the good affine hyperplane w₀·x=1. For a bad test with nonzero right side and with normal not orthogonal to the all-ones direction, its evaluation word cannot be constant: the constant line corresponds to the span of w₀. Subtracting a constant still gives a nonzero codeword. All bad hyperplanes miss at least d slots in both parities.

For e wrong reports and f erasures with 2e+f<d, recover each irreducible valuation of the forced divisor by taking the (e+1)st smallest valuation among the unerased reports. The clean reports are all at least the forced valuation, and at least d−e−f of them attain it. Thus there are neither enough corrupted low values to push the statistic below it nor too few correct exact values to reach it. This is a sufficient decoding statement, not an adaptive lower bound for lies.

## Attaining the projective bound without a parity hole

We choose one nonzero representative of each of N distinct directions in rank r, with **sum zero**. Then the all-ones word belongs to their kernel.

**Rank two.** Choose N−1≥3 finite slopes t and the point at infinity. Assign nonzero coefficients to the finite representatives (1,t), summing to zero and not all equal. For odd count use 1,a,1+a with a≠0,1 and fill with pairs; for even count use 1,1,a,a and fill with pairs. If the weighted sum of slopes is zero, exchange two slopes with unequal coefficients; since the slopes are distinct, this changes the sum to a nonzero value. Give infinity that coefficient to cancel it.

**Full projective sets.** For each rank s≥2, the full set of projective directions can be given nonzero representatives summing to *any prescribed vector*. The zero-sum construction begins with the preceding projective line. Inductively attach all affine points (x,1) outside a projective hyperplane. Their representatives with coefficient one sum to zero, because q≥4 and the sum of the field is zero. For a prescribed nonzero sum, start from zero, rescale one column by any nonzero scalar different from one, and transport the resulting nonzero sum to the target by an invertible linear transformation. The direction set is still the full projective space.

**Shortening in rank r≥3.** Write P=(q^(r−1)−1)/(q−1). By minimality of r, N=n+r≥P+2. Start with all P directions of a hyperplane and take N−P distinct points (x,1) off it. Give the latter nonzero coefficients summing to zero: use pairs and, for odd count, one triple. Their weighted sum is in the hyperplane, so choose the full hyperplane representatives to cancel it by the previous step. The rank is r, and any pair of columns is independent. This proves the optimum for both parities.

## The three-erasure range

Distance four with exactly n+3 columns requires a rank-three check matrix in which any three columns are independent. A set of that kind has size at most q+2: looking from one of its points, no two others may lie on the same one of the q+1 lines through it. The elementary characteristic-two hyperoval reaching q+2 has columns
```
(1,t,t²), t in F_q;   (0,1,0), (0,0,1).
```
Three finite columns have Vandermonde determinant; with one infinite column and two distinct finite slopes the relevant determinant is their difference or its square. Both infinite columns and a finite one also give a basis.

* For 5≤N≤q take N finite slopes. Weight t by the reciprocal of the product of t−u over the other chosen slopes. The sums against 1,t,t² vanish by taking the coefficient of degree N−1 in Lagrange interpolation. All weights are nonzero.
* At N=q+2 use all the finite slopes and both extra columns. Finite coefficients one originally sum to zero in all three coordinates. Add any nonzero δ≠1 to the coefficients at 0 and 1. The new sum is (0,δ,δ), canceled by the two infinite coefficients δ.
* At N=q+1 and q≥8 use all finite slopes and only (0,0,1). Change the coefficients at 0,1,a by adding u(1+a), ua, u, where a≠0,1. The sum changes by (0,0,u(a²+a)), which is canceled by the infinite column. Among nonzero u only three are forbidden by the demand that the modified coefficients stay nonzero.
* At n=2 the quotient is a line with q values. With N probes, balanced multiplicities minimize the largest bad hyperplane occupancy at ceil(N/q). In fact the exact budget for any margin d is d+ceil(d/(q−1)), by solving N−ceil(N/q)≥d. In particular q=4,d=4 needs six, not five.

The rank-two and rank-three checks above are projective geometry statements about labeled fixed-star banks, not statements about unmarked tournament isomorphism classes.

## Replay

Construct and verify the check matrices over F₄, F₈, F₁₆ and F₃₂, with n through 100 for distance 3 and throughout the indicated attainable n+3 range for distance 4. The check is algebraic: rank, zero sum, distinct projective directions and, for distance four, every triple independent. It verifies 447 designs rather than simulating spectral errors.

```js

function field(q,poly){
 const m=(a,b)=>{let t=0;for(;b;b>>=1){if(b&1)t^=a;a<<=1;if(a&q)a^=poly;}return t;};
 const inv=x=>{for(let y=1;y<q;y++)if(m(x,y)===1)return y;throw Error('zero');};
 const V=(len,x)=>Array.from({length:len},(_,i)=>Math.floor(x/q**i)%q);
 const add=(a,b)=>a.map((x,i)=>x^b[i]), scale=(a,t)=>a.map(x=>m(x,t));
 const T=L=>L.reduce(add,Array(L[0].length).fill(0));
 const rank=(cols)=>{
  const piv=[];let d=0;
  for(let x of cols){x=x.slice();for(let i=0;i<x.length;i++)if(x[i]){
   if(piv[i])x=add(x,scale(piv[i],x[i]));else{piv[i]=scale(x,inv(x[i]));d++;break;}
  }}return d;
 };
 const weights=t=>t%2?[1,2,3,...Array(t-3).fill(1)]:[1,1,2,2,...Array(t-4).fill(1)];
 function line(N){
  const t=N-1, w=weights(t), ts=Array.from({length:t},(_,i)=>i);
  const ys=()=>ts.reduce((z,x,i)=>z^m(x,w[i]),0);
  if(!ys()){
   const j=w.findIndex(x=>x!==w[0]); if(j<0)throw Error('line setup');
   [ts[0],ts[j]]=[ts[j],ts[0]];
  }
  return ts.map((x,i)=>scale([1,x],w[i])).concat([[0,ys()]]);
 }
 function all(r,target){
  let S;
  if(r===2)S=line(q+1);
  else S=all(r-1,Array(r-1).fill(0)).map(v=>v.concat(0)).concat(
   Array.from({length:q**(r-1)},(_,i)=>V(r-1,i).concat(1)));
  if(target.some(Boolean)){
   const p=S[0].findIndex(x=>x), j=target.findIndex(x=>x);
   const U=Array.from({length:r},(_,i)=>i).filter(i=>i!==j).map(i=>Array.from({length:r},(_,h)=>+(i===h)));
   U.splice(p,0,scale(target,inv(m(S[0][p],2))));
   S[0]=scale(S[0],3);
   S=S.map(v=>T(U.map((a,i)=>scale(a,v[i]))));
  }
  if(T(S).some((x,i)=>x!==target[i]))throw Error('syndrome');
  return S;
 }
 function dist3(n){
  let r=2;while(n+r>(q**r-1)/(q-1))r++;
  if(r===2)return line(n+r);
  const t=n+r-(q**(r-1)-1)/(q-1);
  const w=t===2?[1,1]:weights(t);
  const A=w.map((a,i)=>scale(V(r-1,i).concat(1),a)), z=T(A);
  return all(r-1,z.slice(0,-1)).map(v=>v.concat(0)).concat(A);
 }
 function dist4(n){
  const N=n+3;
  if(N<=q){
   const pts=Array.from({length:N},(_,i)=>i);
   return pts.map(a=>scale([1,a,m(a,a)],inv(pts.reduce((p,b)=>b===a?p:m(p,a^b),1))));
  }
  const L=Array.from({length:q},(_,a)=>[1,a,m(a,a)]);
  if(N===q+2){L[0]=scale(L[0],3);L[1]=scale(L[1],3);return L.concat([[0,2,0],[0,0,2]]);}
  if(N!==q+1||q===4)throw Error('dist4 range');
  const a=2, u=Array.from({length:q-1},(_,i)=>i+1).find(x=>![x,m(x,a),m(x,1^a)].includes(1));
  L[0]=scale(L[0],1^m(u,1^a)); L[1]=scale(L[1],1^m(u,a)); L[a]=scale(L[a],1^u);
  return L.concat([[0,0,m(u,a^m(a,a))]]);
 }
 function check(A,n,d){
  if(A.some(v=>!v.some(Boolean))||rank(A)!==A.length-n||T(A).some(Boolean))throw Error('check matrix');
  const norm=v=>scale(v,inv(v.find(Boolean))).join();
  if(new Set(A.map(norm)).size!==A.length)throw Error('projective replay');
  if(d===4)for(let i=0;i<A.length;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++)if(rank([A[i],A[j],A[k]])!==3)throw Error('arc');
 }
 let tests=0;
 for(let n=2;n<=100;n++){
  check(dist3(n),n,3);tests++;
  if(n<=q-1&&!(q===4&&n===2)){check(dist4(n),n,4);tests++;}
 }
 return tests;
}
console.log([[4,7],[8,11],[16,19],[32,37]].map(([q,p])=>[q,field(q,p)]));
```
