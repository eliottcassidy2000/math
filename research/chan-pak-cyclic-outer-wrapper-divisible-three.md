# Odd cyclic wrappers pass every dyadic lane but cannot give a prime above three

Let T be any nonempty odd-order tournament, and add two vertices a,b with a→T→b→a, the arrows to and from T meaning uniform orientation. Call the result B(T). Its full directed Hamilton-path count is divisible by **3**, and exceeds 3 unless T is a singleton. Thus the [nested odd families with full dyadic coverage](https://github.com/eliottcassidy2000/math/blob/37c00fc719d0d4eb12cd15b468c2d913f88102e5/research/gauss-chan-pak-odd-nested-all-dyadic-residues.md) cannot supply any new prime-output witnesses. The obstruction applies even to nonsymmetric odd cores.

Let P_T(k) count ordered decompositions into k directed paths with empty slots allowed. If the wraparound b→a is not used, a is first and b last, contributing P_T(1). If b→a is used, the path is the first path of an ordered two-cover, then b,a, then its second path. This contributes P_T(2). In particular this exact count is at least 1+2^|T|, since every subset and its complement admit Hamilton paths (with one empty path allowed).

The [Grinberg–Stanley tournament expansion](https://arxiv.org/html/2307.05569#S1.SS8.SSS3) supplies an integer polynomial P_T(k) with only powers of the same parity as |T|. Indeed, specialize the variables of the Rédei–Berge function to k ones, using the converse tournament if needed so forbidden adjacencies are exactly the strict rises in color. A weakly increasing assignment of colors divides the Hamilton ordering of the vertex set into paths in ordered color slots. In the power-sum expansion every permutation cycle has odd length, with a singleton on every unused vertex; each cycle supplies one factor k. Thus P_T is odd when |T| is odd. It follows that P_T(2)≡P_T(−1)=−P_T(1) mod 3. More sharply, Taylor expansion at −1 says that H(B(T))/3≡P_T'(1) mod 3.

## Exact eventual mod-nine test under repeated wrapping

Write P_j=P_{B^j(T)} and let h_j=P_j(1), A_j=P_j'(1), Z_j=P_j'(0). The ordered-cover recurrence is
```
P_(j+1)(k) = k²P_j(k)+k(P_j(k+1)−P_j(k−1)).
```
Without b→a one chooses a starting slot for a and an ending slot for b independently, excluding the k ways to make the forbidden adjacent arc a→b in a previously empty slot. With b→a a choice of one slot merges two adjacent slots around the new arc. Differentiating and using oddness gives, modulo three,
```
h_(j+1)=0,   A_(j+1)=h_j−A_j−Z_j,   Z_(j+1)=−h_j.
```
Hence Z_j=0 for j≥2, A_2=A_0+Z_0, and A_j then alternates sign. In particular for r≥3,
```
H(B^r(T))/3 ≡ (−1)^(r−3) (P_T'(1)+P_T'(0)) (mod 3).
```
The singleton stable clock alternates 3 and 6 mod nine; the transitive triple is 0 mod nine from the third wrap onward. The latter has 93 paths on the second wrap, so that starting depth matters. This distinguishes proof of modular richness from proof of exact prime attainment. The [seven-vertex odd mirror witnesses](https://github.com/eliottcassidy2000/math/blob/5e6ac7e8a4913297bc4b42fe85f87b1898c2570a/research/riemann-chan-pak-seven-vertex-odd-mirror-prime-residue-sweep.md) and the [two-matched-arc 2,591 witness](https://github.com/eliottcassidy2000/math/blob/55ca10bdaf62c2aee8ec38b3ef1c817193f70941/research/weil-chan-pak-two-reversed-mirror-pairs.md) lie outside this outer-wrapper obstruction.

## Replay

The direct check covers 1,033 labeled odd cores of orders one, three and five. A separate check replays the derivative formula on 220 iterates of odd monomials, which span all odd integer polynomials.
```js
console.log((function(){function h(n,arc){const N=1<<n,D=new Uint32Array(N*n);for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(D[s*n+i])for(let j=0;j<n;j++)if(!(s>>j&1)&&arc(i,j))D[(s|1<<j)*n+j]+=D[s*n+i];return D.slice((N-1)*n).reduce((a,b)=>a+b,0)}
let boards=0;for(const n of [1,3,5])for(let t=0;t<2**(n*(n-1)/2);t++){const U=Array.from({length:n},()=>Array(n).fill(false));let q=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){U[i][j]=!!(t>>q++&1);U[j][i]=!U[i][j];}const H=h(n+2,(i,j)=>i<n&&j<n?U[i][j]:i===n?j<n:i===n+1?j===n:j===n+1);if(H%3||n>1&&H<2**n+1)throw Error([n,t,H]);boards++;}
let steps=0;for(let d=1;d<20;d+=2){let p=Array.from({length:30},(_,i)=>Number(BigInt(i)**BigInt(d)%9n));for(let n=0;n<25;n++){if(n>=3){let a=(d+ +(d===1))%3;if((n-3)%2)a=(3-a)%3;if(p[1]!==3*a)throw Error([d,n,p[1],a]);steps++;}p=p.slice(0,-1).map((v,k)=>k?(k*(k*v+p[k+1]-p[k-1])+90)%9:0);}}
return {boards,steps};})());
```
