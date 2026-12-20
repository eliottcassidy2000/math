# Exact face-compressed deadlines: at most one inactive frequency in a prefix

[Erdős's face compression](https://github.com/eliottcassidy2000/math/blob/5e1b8d394dd9a02d456a3d9bd1b03baf59a9d5fb/research/erdos-gilbreath-shared-face-compression-prefix-deadlines.md) reduces the numerical prefix minimum for a facing register x_C G(y)+Q(x) to a smaller numerical prefix on the y addresses. When deg Q=|C|+1, the correction in the compressed problem is exactly an unrestricted affine form. This covers two cubics sharing one variable, with quadratic G on at most four active variables, regardless of how many other address bits interleave with them.

Let G depend on k named active coordinates among m. For ordinary binary numerical ordering, to minimize the number of ones of G+affine on a prefix it suffices to search all 2^k active linear frequencies and **at most one inactive frequency bit**. For an arbitrary single interval **at most two inactive bits** suffice. One and two respectively are sharp for general G with small active support.

## Proof and algorithm

For frequency w write S(w;I)=Σ_(x∈I) (−1)^(G(x)+w·x). The free affine constant gives minimum weight (|I|−max_w |S(w;I)|)/2. Suppose w has a nonzero inactive bit and let j be its least such bit. Every aligned block of length 2^(j+1) sums to zero: pairing indices that differ at j preserves G and flips the character. In a prefix only the last partial block survives. All higher inactive bits are constant there and hence affect only the overall sign. Drop them all. In an interval there can be two partial endpoint blocks. Higher inactive bits are still constant within each endpoint block, and only their relative sign matters. If the two original signs differ, retain a single higher inactive bit where those blocks differ; otherwise retain none. If there is only one partial block, use the prefix argument. A frequency with no inactive bits already meets either budget.

For numerical evaluation, each endpoint piece is a union of at most m aligned dyadic faces. On any such face first check whether a free inactive frequency would kill its character sum; otherwise sum over the at most 2^k active assignments and multiply by the number of free inactive assignments. Thus the search is polynomial in m for fixed k: the prefix uses at most 2^k(m−k+1) frequencies and the interval at most 2^k[1+(m−k)+binomial(m−k,2)]. This neither assumes the active coordinates are adjacent nor changes their physical order. It gives a sharp prefix count at each length by combining with face compression. Pinning the affine constant or imposing extra coefficient screens is not covered by the compression of frequencies without further checks.

## Why inactive frequencies cannot all be dropped

Use six bits and active mask 21. Let G(x)=1 iff x AND 21 belongs to {0,4,5,16,17}. On [0,33), the unrestricted optimum has four live bits; all active-only affine corrections leave at least five. Adding one inactive frequency attains four. For a separate interval example with six bits, active mask 14, G=1 at active masks {0,6}, and interval [15,46), at most one inactive frequency leaves at least seven hits while two give six. These are register examples, not prime realizations. The sequential prefix problem can only use the first compression, unless genuine additional interval screens are present.

Exact replay checks all 31,744 small prefix/function fixtures and both witnesses:
```js
console.log((()=>{
function pc(j){let r=0;for(;j;j&=j-1)r^=1;return r}
function check(n,A,ones,L){
 const N=1<<n,B=Array.from({length:n},(_,i)=>1<<i).filter(b=>!(b&A));
 let best=0,active=0,reduced=0;
 for(let a=0;a<N;a++){let S=0;for(let x=0;x<L;x++)S+=1-2*(+ones.includes(x&A)^pc(a&x));
  best=Math.max(best,Math.abs(S));
  if(!(a&~A))active=Math.max(active,Math.abs(S));
  if(B.filter(b=>b&a).length<=1)reduced=Math.max(reduced,Math.abs(S));
 }
 if(best!==reduced)throw Error([n,A,L,best,reduced]);return [best,active];
}
const witness=check(6,21,[0,4,5,16,17],33);
if(witness.join()!=="25,23")throw Error(witness);
let tests=0;
for(let n=4;n<=5;n++)for(let A=1;A<1<<n;A++){const p=Array.from({length:1<<n},(_,i)=>i).filter(x=>(x&A)===x);if(p.length!==8)continue;
for(let s=0;s<256;s++){const O=p.filter((x,i)=>s>>i&1);for(const L of [1,3,5,7,9,13,17,23,25,31])if(L<1<<n){check(n,A,O,L);tests++;}}}
return {witness,tests};
})());
console.log((()=>{
const pc=j=>{let r=0;for(;j;j&=j-1)r^=1;return r};let seed=674;const rng=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(let tr=0;tr<3000;tr++){const n=6,N=1<<n,A=rng()&63,g=Array.from({length:N},()=>rng()>>>31),f=g.map((_,i)=>g[i&A]);let L=(rng()>>>15)%N,H=L+1+(rng()>>>15)%(N-L),max=0,m1=0,m2=0,site=0;
for(let a=0;a<N;a++){let S=0;for(let i=L;i<H;i++)S+=1-2*(f[i]^pc(a&i));const t=((a&~A).toString(2).match(/1/g)??[]).length;if(Math.abs(S)>max){max=Math.abs(S);site=a}if(t<=1)m1=Math.max(m1,Math.abs(S));if(t<=2)m2=Math.max(m2,Math.abs(S));}if(m2!==max)throw Error("two");if(max>m1)return {n,A,L,H,max,m1,site,ones:f.flatMap((y,i)=>y&&((i&A)===i)?[i]:[])};}
return null;
})());
```

This is an order-preserving alternative to changing coordinates to simplify a quadratic polar form. In the Gilbreath application the binary plateau and higher marks still have to be certified before invoking it.
