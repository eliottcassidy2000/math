# Reversing one prime word gives a sign test for reversible Markov proxies

[Hadamard's two-state seam law](https://github.com/eliottcassidy2000/math/blob/88bfe59713be9db3a2cebd1234043ab6991a6180/research/hadamard-gilbreath-asymmetric-markov-two-block-seam-law.md) constrains an ordinary gap-word comparison to one signed residual shape. Reversing the second word gives a different, parameter-free restriction: in **any stationary reversible Markov chain on the observed residue states**, at even bridge length the reversed-match excess over independently selected words is nonnegative. Along even bridge lengths it is nonincreasing and completely monotone. This holds for any finite number of residue states, not just two, and does not require positive transition eigenvalues.

For a stationary chain with kernel P, take the two length-(K+1) label blocks at starts 0 and D≥K, write g=D−K, and let W be the K adjacent gap XORs (or any named reversible block readout in which reversing the labels reverses the word). For a word w let u_w(x)=Pr(W=w | first label x)−Pr(W=w). Reversibility makes the distribution of the left word given its **last** label the reverse of this one. Therefore
```
Pr(W_left = reverse(W_right)) − Pr(independent reversed match)
 = sum_w <u_w, P^g u_w>_pi.
```
The value at g=2h is a sum of powers λ_i^(2h) with nonnegative coefficients (or use self-adjointness to write each term as ||P^h u_w||²). The same argument gives a positive semidefinite matrix of centered forward-versus-reversed block readout covariances. Hence every finite difference of order j of the even-bridge excess has sign (−1)^j. The proof needs the gap words to be disjoint but permits them to share the seam label (g=0).

## Actual mod-4 prime words

On the [same K=8, 30-million census](https://github.com/eliottcassidy2000/math/blob/ce5999a49bd066ba0a085516fc9174e6891fb625/research/littlewood-gilbreath-dyadic-pools-are-prime-residue-block-matches.md), touching starts D=8 give **7,560 reversed matches** versus **8,176.71** for the product of the exact observed word marginals. At D=16 the sign reverses: **8,266** versus **8,176.68**. Ordinary (nonreversed) matches at D=8 showed an excess instead. Thus the distinction is in the ordered block words, not only their count of agreeing bits.

The observed reversed-match deficits are incompatible with an exact identification of those finite frequencies with the reversible stationary model probabilities. This is not a statistical rejection: starts overlap, the marginals are empirical, and no concentration theorem or asymptotic conclusion for the actual primes is invoked. A reversible hidden Markov model with an independent emission at each state has the same nonnegativity at positive bridge lengths if the seam conditions are on the hidden states. At touching blocks their shared emission needs to be included in the seam state; the direct observed-state theorem above has no such qualification.

## Integer replay

```js

function audit(N){
 const sieve=new Uint8Array(N+1),p=[];
 for(let i=2;i<=N;i++)if(!sieve[i]){p.push(i);for(let j=i*i;j<=N;j+=i)sieve[j]=1;}
 const signs=Uint8Array.from(p.slice(1),x=>(x>>1)&1);
 const G=new Uint8Array(signs.length-1);
 let g0=0;for(let i=0;i<G.length;i++){G[i]=signs[i]^signs[i+1];g0+=G[i]===0;}
 const K=8,S=1<<K, words=new Uint8Array(G.length-K+1);let v=0;
 for(let j=0;j<K;j++)v|=G[j]<<j;
 for(let j=0;j<words.length;j++){words[j]=v;if(j+1<words.length)v=v>>1|G[j+K]<<(K-1);}
 const rev=new Uint8Array(S);for(let u=0;u<S;u++)for(let j=0;j<K;j++)rev[u]|=(u>>j&1)<<(K-1-j);const out=[];
 for(const D of [8,16,32,64,128,256,1024,8192,65536,524288]){
  const A=new Int32Array(S),B=new Int32Array(S),C=new Int32Array(S);
  let same=0,opp=0,revm=0;const m=words.length-D;
  for(let i=0;i<m;i++){
   const x=words[i],y=words[i+D];A[x]++;B[y]++;C[x^y]++;revm+=x===rev[y];
   if(x===y){if(signs[i]===signs[i+D])same++;else opp++;}
  }
  const U=new Float64Array(S);for(let x=0;x<S;x++)for(let y=0;y<S;y++)U[x^y]+=A[x]*B[y];
  let emp=0,unif=0;for(let j=0;j<S;j++){emp+=Math.abs(C[j]/m-U[j]/m/m)/2;unif+=Math.abs(C[j]/m-1/S)/2;}
  let PC=0;for(let j=0;j<S;j++)PC+=A[j]*B[rev[j]];out.push({D,m,revm,prod:PC/m,score:m*revm-PC});
 }
 return {g0,G:G.length,out};
}
const z=audit(30000000);
if(z.out[0].score!==-1145749926||z.out[1].score!==165950923)
 throw Error(JSON.stringify(z.out.slice(0,2)));
```
