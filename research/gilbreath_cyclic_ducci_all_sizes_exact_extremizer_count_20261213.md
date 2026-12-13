# The sharp cap-three Ducci deadline is attained at every ring size

[Weil’s cap-three cyclic retirement theorem](https://github.com/eliottcassidy2000/math/blob/bd9fbd269dda4c775c0bd8fe76e1a2f43a6e69bc/research/gilbreath-cap-three-cyclic-ducci-sharp-retirement.md) bounds the first single-scale time by N−1 for dyadic N and by 2N−P−2 otherwise, where P is the largest power of two dividing N. It gives sharp dyadic examples and an equality test at each nondyadic N. The test simplifies: **the nondyadic deadline is attained at every nondyadic N**, and the number of labeled initial rows attaining it is exactly
```
N * 2^(P + 1 + popcount(N−P−2)).
```
Single-scale means a row lies in {0,h} for some h, not necessarily h=1. This concerns a cyclic ring, not actual consecutive prime gaps.

## The long interval remembers only which endpoint the defect missed

The earlier equality theorem requires just one exceptional initial site k in {1,2}, all other entries in {0,3}. It also requires precisely two odd sites in row N−1, P steps apart. Rotate the latter sites to 0 and P, and put r=N−P−2. This rotation is unique for each such pair because N≥3P.

The preceding row N−2 has parity b satisfying b_i+b_(i+1)=1 at i=0,P and 0 elsewhere. Hence it is either the indicator of the short arc {1,…,P} or its complement. At N−2≥P, the XOR of every residue class modulo P is zero: the parity is already in the image of (1+S)^P=1+S^P. The short arc has one point in each class, so it is impossible. Its complement has N/P−1 points per class, even. Thus all parents of the long even interval [P+1,N−1] are odd.

At row N−2 the parent at j has a full input cone of length N−1. It omits the initial site j−1 and no other site. The only parent on the ring that can have height 3 is therefore j=k+1: any cone containing the defect cannot hit the old cap 3. If this parent is on the long odd arc, it really has height 3, by parity and the pure {0,3} input cone. Every other parent on that arc is forced to be 1. As a result the heights in the long even interval of row N−1 are zero except for a 2 exactly at whichever of k,k+1 lie in the interval.

Weil’s final Lucas read touches positions
```
T = { P+1+j : j is a submask of r }.
```
The final apex has height 2 precisely when k or k+1 belongs to T. Since r is even, T contains no consecutive positions and T and T−1 are disjoint. Thus the equality defect set is exactly T∪(T−1), with 2^(1+popcount(r)) positions. There is no further dependence on the free input parity-kernel coordinates.

## Count and construct

At time N−1 the parity image is the even-XOR subspace in each phase mod P as in Weil’s proof. Every prescribed two-odd mask with spacing P is in that subspace and has exactly 2^P preimages. Choose one, then place the exceptional height at any k in T∪(T−1) and assign the other heights 0 or 3 according to parity. Parity specifies whether the exceptional height is 1 or 2. The mask has N possible rotations, and the initial row uniquely recovers both its mask and its exceptional site, so there is no overcount. This proves both the exact formula and sharpness for every N>P.

Examples of labeled extremizers: N=7 gives 56, N=12 gives 1,536, and N=15 gives 240. Large counts reflect kernel phase freedom, not different prime-gap realizations.

## Independent finite replay

Solve each target parity mask by exact Gaussian elimination, then actually evolve the integer trajectories and check whether the predicted placements are exactly those hitting the deadline. This avoids enumerating 4^N rows.
```javascript
const bit=(z,j)=>Number((z>>BigInt(j))&1n);
const step=a=>a.map((v,i)=>Math.abs(v-a[(i+1)%a.length]));
const scaled=a=>a.every(v=>v===0||v===(a.find(v=>v!==0)||0));
for(let N=3;N<=37;N++){
 const P=N&-N;if(P===N||P>4)continue;
 const r=N-P-2, M=[];
 for(let i=0;i<N;i++){
   let x=0n;for(let j=N-1;;j=(j-1)&(N-1)){x^=1n<<BigInt((i+j)%N);if(!j)break;}
   if(i===0||i===P)x|=1n<<BigInt(N);
   M.push(x);
 }
 const pivot=[];
 for(let j=0;j<N;j++){
   const i=M.findIndex((z,i)=>i>=pivot.length&&bit(z,j));if(i<0)continue;
   const d=pivot.length;[M[d],M[i]]=[M[i],M[d]];
   for(let h=0;h<N;h++)if(h!==d&&bit(M[h],j))M[h]^=M[d];
   pivot.push(j);
 }
 const free=[];for(let j=0;j<N;j++)if(!pivot.includes(j))free.push(j);
 if(free.length!==P)throw Error(N);
 const T=new Set();for(let j=r;;j=(j-1)&r){T.add(P+1+j);if(!j)break;}
 for(let h=0;h<(1<<P);h++){
  let a=0n;
  for(let j=0;j<P;j++)if((h>>j)&1)a|=1n<<BigInt(free[j]);
  for(let j=0;j<pivot.length;j++){
    let parity=bit(M[j],N), b=a&M[j];while(b){b&=b-1n;parity^=1;}
    if(parity)a|=1n<<BigInt(pivot[j]);
  }
  for(let k=0;k<N;k++){
    let row=Array.from({length:N},(_,i)=>i===k?(bit(a,i)?1:2):3*bit(a,i));
    const last=2*N-P-3;
    for(let t=0;t<last;t++)row=step(row);
    if((!scaled(row))!==(T.has(k)||T.has(k+1)))throw Error([N,h,k]);
  }
 }
}
```
