# A palindromic Pascal target beats the two-width reconstruction threshold

This continues the [fixed-width Pascal pool analysis](https://github.com/eliottcassidy2000/math/blob/21c7a619e1caf01eab973a9f9ac479aa1b4f81be/research/weil-gilbreath-staggered-overlap-pascal-pooling.md) and the [endpoint graph criterion](https://github.com/eliottcassidy2000/math/blob/4767d2729512ee10645c81305daf3ce01a0615c8/research/gilbreath-staggered-loss-endpoint-graph.md). For coprime widths 3≤u<v, with all intervals of both widths available, the sharp cutoff for **all palindromic integer linear targets** is N=u+v−3 input entries. The entire row needs N=u+v−2, the familiar [Fine–Wilf](https://doi.org/10.1090/S0002-9939-1965-0174934-9) threshold applied to the N+1 prefix addresses. The one-site saving works integrally, hence also modulo every modulus.

## Proof

Use prefix addresses 0,…,N, and put an edge between addresses differing by u or v. A target on the input cells becomes charges at the prefix vertices by putting +c_j at j and −c_j at j+1 for each target coefficient c_j (using reversed prefix differences is equivalent). Sums of interval queries recover the target exactly iff every component has total charge zero: necessity follows by adding a constant to its prefix values, and sufficiency by routing the charges along a tree in each component. This also holds modulo any modulus.

A palindromic coefficient vector gives antisymmetric charges under reflection j→N−j. All palindromic targets are recovered precisely when reflection fixes every component setwise. In the converse direction, if a component moves, put +1 at one prefix vertex and −1 at its reflected vertex. These antisymmetric charges integrate to a palindromic coefficient vector and do not balance on the original component.

For N≥u−1, fold the width-u paths to the u residue classes. The width-v edges sit on one cycle because u and v are coprime. At N=u+v−3 exactly two edges of that cycle are missing, those starting at residues u−2 and u−1. Reflection sends a start j to N−v−j=u−3−j modulo u, so exchanges the missing edges and reverses the cyclic order. It fixes each of the two remaining paths setwise. One additional input site restores connectivity.

Before N=u+v−3, at least three edges of the residue cycle are missing, allowing zero present edges if N<v. A reflection of a geometric cycle has only two fixed points. A preserved path component (including an isolated vertex) must contain a fixed point; hence some component moves. When N<u−1 there are no queries and the constant target already fails. These arguments give the stated sharpness, independent of the coefficient modulus.

## The 27/127 fixture

At width pair (27,127), full reconstruction needs 152 entries, but every palindromic target, including the exact integer Pascal sum, is read at 151. For the specific binomial target C(N−1,j), the first width supporting a mod-2 read is 135, and mod 4 first works at 151. The exact integer cutoff for this target is also 151. The exceptional odd-modulus condition at N=149 and 150 is divisibility of `99291187127638296302975838845199797832790`: at each of those sizes this is precisely the gcd of the component charge totals. There is no assertion about actual prime arrays or about a Collatz orbit: 27 and 127 name pool widths here.

Exact replay:
```js
function gcd(a,b){return b?gcd(b,a%b):a<0n?-a:a;}
function setup(u,v,N){
 const p=Array.from({length:N+1},(_,i)=>i),f=x=>p[x]===x?x:p[x]=f(p[x]);
 for(const w of [u,v])for(let j=0;j+w<=N;j++)p[f(j+w)]=f(j);
 return p.map((_,j)=>f(j));
}
function imbalance(u,v,N){
 const p=setup(u,v,N),C=Array(N+1).fill(0n);
 let b=1n;
 for(let j=0;j<N;j++){C[p[j]]+=b;C[p[j+1]]-=b;b=b*BigInt(N-1-j)/BigInt(j+1);}
 return C.reduce(gcd,0n);
}
for(let u=3;u<=25;u++)for(let v=u+1;v<=40;v++){
 if(gcd(BigInt(u),BigInt(v))!==1n)continue;
 for(let N=1;N<=u+v+1;N++){
  const p=setup(u,v,N),s=p.every((x,j)=>x===p[N-j]);
  if(s!==(N>=u+v-3))throw Error([u,v,N]);
 }
}
for(let N=1;N<=152;N++){
 const a=imbalance(27,127,N);
 if((a%2n===0n)!==(N>=135))throw Error('mod2 '+N);
 if((a%4n===0n)!==(N>=151))throw Error('mod4 '+N);
 if((a===0n)!==(N>=151))throw Error('integer '+N);
 if((N===149||N===150)&&a!==99291187127638296302975838845199797832790n)throw Error('exception '+N);
}

```
