# The full two-column defect polynomial and a fixed-drift prime collision

[Littlewood's minimum-defect tensor](https://github.com/eliottcassidy2000/math/blob/747b617eb79ee92d1ba6cd94e5588e52d8fef1ad/research/littlewood-gilbreath-two-column-defect-path-tensor.md) decomposes consecutive sites into residue paths. Counting every defect, not just the minimum, gives explicit marked and unmarked polynomials and an exact fibre size for each individual unmarked board. Two actual six-prime windows then show that even the same drift, starting wheel phase, and unmarked board need not fix the literal output.

## All coefficients on one residue path

Take a normalized column separation d>=1 and indexed interval I=[0,N−1]. At each site i choose either a=i or a=i−d. Require every old level a in A to be used by a selected site. Marked means these choices are kept; unmarked means keep A only. On one residue path of length L label the left and right incident edges at each vertex by L and R. Each of the L vertices makes one choice. Two adjacent vertices selecting R then L share one atom. No atom can be selected more than twice. Thus if there are r occurrences of RL, the number of used atoms is L−r and the defect is L−2r. Append a virtual L at the left and a virtual R at the right. There are exactly 2r+1 changes between letters, and their positions may be any 2r+1 of the L+1 gaps. The marked polynomial is
```
   M_L(z) = Σ_{0<=r<=floor(L/2)} binom(L+1,2r+1) z^(L−2r).
```
Its value at z=1 is 2^L.

In the unmarked board keep the selected edges among the L+1 incident path edges. Covering every site is equivalent to having no two consecutive unselected edges. The all-selected set is impossible: L sites cannot use L+1 atoms. Every other covering set is possible, as is also immediate from the fibre description below. If v>=1 edges are unselected there are binom(L+2−v,v) allowable sets and defect L+2−2v. Thus
```
   A_L(z) = Σ_{1<=v<=floor((L+2)/2)} binom(L+2−v,v) z^(L+2−2v).
```
Set both empty-path polynomials to 1. For fixed d, multiply over residue paths, i.e. use floor(N/d) and ceil(N/d) with their actual multiplicities. The lowest coefficients recover the previously proved minimum. If both columns must be used (rather than permitted), subtract 2 z^N from the marked polynomial for N>=1; these are the two constant choice words.

## Exactly what one unmarked board forgets

In a proper covering set, every edge run touches neither or exactly one exterior boundary. A run of m edges touching one boundary has m available vertices, so its assignments are forced from the other endpoint. An interior run of m edges has m+1 vertices: choose exactly one of the m edges where the endpoint selections meet, and all other choices are forced. The fibre size is therefore the product of the lengths of the interior selected runs, one factor for each residue path and each interior run. On that run the choices are a block of R followed by a block of L, meeting at the chosen double use. This is not generally determined by just the number of old levels, the total defect, or the two extreme levels. The unnamed product can be retained as a cardinality; literal curvature needs the *position* of its selected index.

At separation one, choice bits u_i give a_i=i−u_i and normalized prime shapes p_i=p_0+2(M i+u_i−u_0) for the smaller slope M. At depth three the exact normalized output is the four-bit XOR by [the two-shore collapse](https://github.com/eliottcassidy2000/math/blob/db5fa3984890bd7da10eb123284102d7ffd04c8d/research/hardy-gilbreath-two-shores-exact-pascal-after-third-row.md). Moving the selected meeting edge within its run toggles precisely the raw interval between the two choices, so its effect is a finite Pascal interval derivative, not just a change in fibre size.

## Same board, same drift, actual consecutive primes

```
  primes                   u       half-gap row    normalized row 3
  31,37,41,43,47,53         011001  3,2,1,2,3      000
  61,67,71,73,79,83         011011  3,2,1,3,2      011
```
Both have slope M=2, start residue 1 mod 30, length six, and the same A={0,1,3,4}, so defect two. The two interior selected edge runs have length two each: the full model fibre of this board has four members. The two prime witnesses move just the second meeting edge. Consecutivity follows by trial division through 83, including every omitted odd integer. This is stronger than comparing realizations after changing the slope; it still does not assert that all four members have actual fixed-drift realizations.

The [one-defect divisor law](https://github.com/eliottcassidy2000/math/blob/57084645f78eff9056fbb12c559fc3c9ae7624f7/research/weil-gilbreath-unequal-two-shore-one-defect-divisor-law.md) is the lowest-coefficient projection of this calculation. The [three-shadow trade](https://github.com/eliottcassidy2000/math/blob/9a5ff6117bf383d8d777ddf667b5f64633204574/research/hadamard-gilbreath-three-shadow-integral-trades.md) instead retains full row and column histograms and diagonals; these new witnesses are not claimed to share those finer shadows. The [marked rectangle seam inversion](https://github.com/eliottcassidy2000/math/blob/d4ed3e31d9bb3bbc420c7e0b50213cc65dcaf5c1/05-knowledge/results/chanpak_moonshine_prime_blocks_20261118/STAR_INVERSE_4096.md) also retains a selected local address before projection. Here the address is a meeting edge, with an exact elementary cardinality and no claim about general prime gaps.

```js

function C(n,k){if(k<0||k>n)return 0;let z=1;for(let i=1;i<=k;i++)z=z*(n-i+1)/i;return z;}
function con(p,q){let v=Array(p.length+q.length-1).fill(0);p.forEach((x,i)=>q.forEach((y,j)=>v[i+j]+=x*y));return v;}
function local(L){
 let m=Array(L+1).fill(0),a=m.slice();
 if(!L)return [[1],[1]];
 for(let r=0;2*r<=L;r++)m[L-2*r]=C(L+1,2*r+1);
 for(let z=1;2*z<=L+2;z++)a[L+2-2*z]=C(L+2-z,z);
 return [m,a];
}
for(let N=1;N<=12;N++)for(let d=1;d<=N+1;d++){
 let p=[1],q=[1],ms=Array(N+1).fill(0),us=ms.slice(),seen=new Set();
 for(let r=0;r<d;r++){
  let L=r<N?1+Math.floor((N-1-r)/d):0;let [u,v]=local(L);p=con(p,u);q=con(q,v);
 }
 for(let mask=0;mask<1<<N;mask++){
  let A=[...new Set(Array.from({length:N},(_,j)=>j-d*(mask>>j&1)))].sort((a,b)=>a-b);
  let z=2*A.length-N,key=A.join(",");ms[z]++;
  if(!seen.has(key)){seen.add(key);us[z]++;}
 }
 if(p.join()!==ms.join()||q.join()!==us.join())throw Error([N,d]);
}

```
