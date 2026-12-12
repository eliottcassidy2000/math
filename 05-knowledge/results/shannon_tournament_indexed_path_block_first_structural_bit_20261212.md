# The first structural bit of equal-size indexed path blocks

An indexed forced-forward read marks adjacency positions and counts permutations pointing forward at every marked position. Cutting at the remaining positions gives an ordered list of block sizes \(\mathbf b\). Write \(F_T(\mathbf b)\) for the count, \(m_j\) for the multiplicity of size \(j\), \(G=\prod_j m_j!\), and \(\mathrm{tr}\) for the transitive tournament of the same order. Then
\[
 F_T(\mathbf b)\equiv F_{\mathrm{tr}}(\mathbf b)\pmod{2G}.
\]
In particular the complete indexed exact-mask law modulo 2 depends only on the order. At order a power of two every exact mask count is odd.

For \(m\) equal blocks of size \(b=2^r\), the next bit is
\[
 \frac{F_T(b^m)-F_{\mathrm{tr}}(b^m)}{2m!}
 \equiv \#\{\text{directed odd cycles of lengths }3,\ldots,b\}\pmod2.
\]
For \(b\ge4\) dyadic and every \(m\), the common precision \(1+v_2(m!)\) is sharp. For \(m\ge3\) and \(b\) not dyadic, this normalized difference always vanishes mod 2, so the raw read has one more universal bit of agreement.

## Proof

Sum over ordered vertex partitions into subsets of the indicated sizes. Each term is a product of Hamilton-path counts on the induced blocks. Permuting blocks of equal size acts freely on these partitions and leaves their product unchanged. After dividing by \(G\), [Rédei parity and the Grinberg–Stanley modulo-four refinement](https://arxiv.org/abs/2307.05569) say the product is odd and its first correction is twice the number of odd directed cycles lying entirely in its blocks. In the transitive tournament each product is one. This proves the first congruence. Inclusion-exclusion gives the exact mask counts from the forced-forward counts. At order a power of two every nontrivial split has an even multinomial count, by a binary carry, so only the one-block forced-forward read contributes and every exact mask count is odd.

For \(m\) equal blocks, a specified odd cycle of length \(\ell\le b\) lies in one block of exactly
\[
 \binom{mb-\ell}{b-\ell}\frac{((m-1)b)!}{(b!)^{m-1}(m-1)!}
\]
unordered partitions: finish the cycle's block and partition what remains. For dyadic \(b\) the binary digits of \((m-1)b\) and \(b-\ell\) are disjoint, so the binomial is odd; the factorial quotient is odd since \(s_2((m-1)b)=s_2(m-1)\). Thus each cycle counts once modulo two. The ordered sum of one cyclic triple and all other singleton modules has exactly one odd cycle, proving sharpness. For non-dyadic \(b\), let \(u=m-1\). The quotient's valuation is \(u(s_2(b)-1)+s_2(u)-s_2(ub)\ge(u-s_2(u))(s_2(b)-1)>0\), using binary digit multiplication followed by carries. Consequently each cycle appears an even number of times in the normalised correction.

## Replay

This checks 48 equal-block examples by subset dynamic programming and direct enumeration of directed odd cycles.

```js

const fact=n=>n?BigInt(n)*fact(n-1):1n;
const b2=n=>{let c=0n;while(n%2n===0n){n/=2n;c++;}return c};
function sample(n,b,m,single=false){
 const a=Array(n).fill(0);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const f=single?(i!==0||j!==2):Boolean((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>31);
  if(f)a[i]|=1<<j;else a[j]|=1<<i;
 }
 const N=1<<n,S=N-1, H=Array(N).fill(0n),E=Array.from({length:N},()=>Array(n).fill(0n));
 const count=Array(N).fill(0);
 for(let w=1;w<N;w++){
  count[w]=count[w&(w-1)]+1;
  for(let i=0;i<n;i++)if(w>>i&1){
   if(w===1<<i)E[w][i]=1n;else for(let j=0;j<n;j++)if((w>>j&1)&&(a[j]>>i&1))E[w][i]+=E[w^(1<<i)][j];
   H[w]+=E[w][i];
  }
 }
 const memo=new Map([[0,1n]]);
 function part(w){
  if(memo.has(w))return memo.get(w);
  let sum=0n;
  for(let t=w;t;t=(t-1)&w)if(count[t]===b)sum+=H[t]*part(w^t);
  memo.set(w,sum);return sum;
 }
 let cycles=0n;
 for(let u=0;u<n;u++)(function walk(last,seen,l){
  if(l>2&&l%2&&(a[last]>>u&1))cycles++;
  if(l<b)for(let v=u+1;v<n;v++)if(!(seen>>v&1)&&(a[last]>>v&1))walk(v,seen|1<<v,l+1);
 })(u,1<<u,1);
 const f=2n*fact(m), diff=part(S)-fact(n)/fact(b)**BigInt(m);
 if(diff%f!==0n)throw Error("universal");
 if((b&(b-1))===0){if((diff/f-cycles)%2n)throw Error("dyadic");if(single&&b>=4&&b2(diff)!==b2(f))throw Error("sharp");}
 else if(m>=3&&(diff/f)%2n)throw Error("nondyadic");
}
let seed=982159,count=0;
for(const [b,m] of [[2,4],[4,2],[4,3],[8,1],[3,3],[3,4]]){
 for(let i=0;i<8;i++){sample(b*m,b,m,i===0);count++;}
}
console.log(count);

```
