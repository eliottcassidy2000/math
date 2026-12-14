# Overlapping Lucas stars reduce the prime-sign test, sharply

[Lagrange's sparse terminal bank](https://github.com/eliottcassidy2000/math/blob/7974f4644a99fc8f317c914a98117b9fc0ca4563/research/gilbreath_right_edge_sparse_low_order_prime_correlation_bank_20261214.md) asks for mean pair cancellation between all retained drivers. It suffices to check pairs sharing all but one address bit. With the same long suffix left for separate checks, this lowers the quadratic-bank test from 24 prime labels to 16, and the cubic test from 56 to 32. The reduction is exact; the resulting correlation estimate for consecutive primes is not proved.

## Local stars suffice for the global cap

Use L=2^b with b=floor(log2 n)−d, and the last complete L-block as in the source. At a particular endpoint the m=2^popcount(h) labels in each low lane are disjoint from other lanes, with m<=2^d. Keep exactly the a-subsets of the b low-address bits. This is asymptotically the same driver count as keeping all sets of size at most a. Write X_U for the signed driver, Z=sum_U X_U, and for each (a−1)-subset C write Z_C=sum_{U⊃C, |U|=a} X_U. Let J=binom(b,a−1) and r=b−a+1. Then each driver belongs to a stars, and the bank cardinality is H=Jr/a. Hence, identically,
\[
Z^2=\frac1{a^2}\Big(\sum_C Z_C\Big)^2
\le \frac{J}{a^2}\sum_C Z_C^2.
\]
Normalize by H^2 and average on any fixed dyadic n-range: the right hand side is 1/r plus (1−1/r) times the mean signed pair product over the ordered distinct pairs in these stars. Thus just o(1) cancellation in this restricted, same-star average gives o(H²) for the imbalance variance. The standard second-moment bound then funds c log² p_n for density one if a=2 and c<1/(2(log 2)²), or any fixed c if a>=3. This uses the same separate height/next-gap cap and leaves the same final <2L drivers unchecked.

Two distinct members U,V of a star share exactly a−1 bits. Their submask families have symmetric difference of size 2^(a+1)−2·2^(a−1)=2^a. The underlying prime-label character therefore involves m·2^a labels, not the worst-case m(2^(a+1)−2). At d=2 this is at most 16 for a=2, or 32 for a=3. The locations depend on n and are not fixed-word statistics for consecutive primes.

## The order cannot be lowered by assuming only fair small marginals

For fixed lane size m, there is an explicit fair binary input distribution that is (m·2^a−1)-wise independent on the raw labels, but **all** a-subset drivers are zero (all X_U=+1). In particular this test cannot be replaced by nothing more than fairness of all raw-label marginals of smaller order.

First prescribe the low-lane parities \(\ell_v\) uniformly subject to
\[
\bigoplus_{v\subseteq U}\ell_v=0\qquad (|U|=a).
\]
Each equation vector, as a length-2^b word at address v, is the Boolean polynomial \(\prod_{i\notin U}(1+v_i)\). Any nonzero combination has degree at most b−a, hence Hamming weight at least 2^a; equality holds for a single equation. For completeness, the degree bound for weight follows by induction: on a variable with a nonzero binary derivative, each 1 of that derivative forces a 1 in one of the two slices, and the derivative has degree one less in one fewer variable. A nonzero constant satisfies the bound directly. The equation vectors are independent because the address U of size a occurs in its own row alone, so these equations give precisely the dual code constraints. Uniform sampling on the kernel is thus (2^a−1)-wise independent on lane bits: any selected smaller set admits no dual relation and its projection is surjective.

Now fill each raw lane uniformly and independently conditional on its lane parity. Any partial read of fewer than m bits in a lane is uniform even conditional on that parity. Below m·2^a raw labels, at most 2^a−1 complete lanes can be present, whose parities are independent fair as just proved. This gives the asserted independence. For a=2,m=4 even 15-wise independence is compatible with the whole quadratic bank paying zero. This toy obstruction does not model actual primes and does not preclude different arithmetic input proving the needed pair cancellation.

## Replay

The replay enumerates 2,222 nonempty combinations in small dual codes and directly scans actual endpoints 4096 through 16,384. Mean signed same-star pair products on this finite range are −2128/11060520 (quadratic bank) and −6812/42768180 (cubic bank). The homogeneous quadratic bank does not yet fund the finite log² p caps in that range; the homogeneous cubic bank funds 10,536 of 12,289. The larger inhomogeneous bank has different finite performance. These calibrations are not estimates at unbounded endpoints.

~~~js
const bits=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
function dual(){
 let count=0;
 for(let b=2;b<=5;b++)for(let a=1;a<=b;a++){
 const words=[],L=1<<b;for(let u=0;u<L;u++)if(bits(u)===a){
  let v=u,word=0n;for(;;v=(v-1)&u){word|=1n<<BigInt(v);if(!v)break;}words.push(word);
 }
 let min=1e9;for(let t=1;t<1<<words.length;t++){
  let z=0n;for(let j=0;j<words.length;j++)if(t>>j&1)z^=words[j];
  let w=0;for(;z;z&=z-1n)w++;min=Math.min(min,w);count++;
 }
 if(min!==1<<a)throw Error([b,a,min]);
 }return count;
}
function explicit(){
 const N=16384,T=4096,S=new Uint8Array(200000),p=[];
 for(let x=2;p.length<=N;x++)if(!S[x]){p.push(x);for(let z=x*x;z<S.length;z+=x)S[z]=1;}
 const b=p.map(x=>((x-1)>>1)&1),res=[];
 for(let a=2;a<=3;a++){
  let num=0,den=0,hit=0,bad=[];
  for(let n=T;n<=N;n++){
   const s=31-Math.clz32(n),L=1<<(s-2),h=Math.floor(n/L)-1, Y=new Uint8Array(L),star=new Int8Array(L);
   for(let x=0;x<L;x++)if(bits(x)<=a){for(let q=h;;q=(q-1)&h){Y[x]^=b[n-L*q-x];if(!q)break;}}
   let W=0;
   for(let u=0;u<L;u++)if(bits(u)===a){
    let parity=0;for(let v=u;;v=(v-1)&u){parity^=Y[v];if(!v)break;}W+=parity;
    for(let v=u;v;v&=v-1)star[u^(v&-v)]+=1-2*parity;
   }
   const k=s-2-a+1;
   for(let j=0;j<L;j++)if(bits(j)===a-1){num+=star[j]**2-k;den+=k*(k-1);}
   const goal=2*Math.floor(Math.log(p[n])**2/2);
   if(2+2*W>=goal)hit++;else if(bad.length<10)bad.push([n,p[n],2+2*W,goal]);
  }
  res.push([a,num,den,num/den,hit,bad]);
 }return res;
}
console.log(dual(),JSON.stringify(explicit()));
~~~
