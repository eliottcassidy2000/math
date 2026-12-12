# A data-dependent Pascal-lane certificate for whole Gilbreath extension blocks

**Finite prime-prefix result.** The first 100,000 primes, ending at 1,299,709, satisfy the left-edge rule, and certify the next **1,777 arbitrary appends** whose ordinary gaps are even and at most 114. No observed continuation is needed for this guarantee. This verifies robustness of a specific finite prefix, not a new prime-range verification record and not an all-prefix proof.

The proof strengthens the [uniform popcount block certificate](./kaczynski_gilbreath_linear_block_extension_certificate_20261212.md) by retaining the actual binary word on the terminal suffix. Its upper branch is an exact pair of operations: integer contraction in a bounded strip, then a binary matrix in independent dyadic lanes.

## Keep the integer drain, but do not discard the actual drive

Let the old right diagonal of the normalized half-gap triangle have a suffix \(a\in\{0,1\}^n\). All old readings and every proposed incoming half-gap are at most \(K\). The right diagonals after \(j\) appends obey
\[
 y^{(j)}_{i+1}=|y^{(j)}_i-y^{(j-1)}_i|.
\]
They stay in \([0,K]\). In the \(j\)-column strip driven by \(a\), start at the first 1 of \(a\), advance \(j\) positions, and then repeat from the first unused 1; do this at most \(K-1\) times. Let \(T_j\) be the resulting greedy end index, when all these restarts fit. This is [the parallel maximum-drain argument](https://github.com/eliottcassidy2000/math/commit/558b8913caef49f59db45a31db870d4363f32727): each such block lowers the maximum by one until it is binary. The exact positions of the ones determine \(T_j\), rather than a uniform allowance in numbers of ones. All the new columns stay binary from the resulting cutoff to the ends of their diagonals.

Write \(A=a_{[T_j,n)}\), of length \(L\), and let \(B\) be the unknown terminal \(j\)-th diagonal beginning at this cutoff, of length \(L+j\). The binary difference equation across the strip now reads
\[
 D^j B=A,\qquad D=I+\text{forward shift}.
\]

## Complementary dyadic lanes

Take \(Q\) to be the least power of two at least \(j\) and \(d=Q-j\). Since \(D^Q=I+\text{shift}^Q\), the data on \(A\) imply the necessary constraint
\[
 B_i+B_{i+Q}=(D^dA)_i,\qquad 0\le i<L-d.
\]
Solve this longer-step equation by starting each residue lane modulo \(Q\) at zero. Every other solution independently complements each lane. If the constructed lane has length \(n_r\) and weight \(w_r\), all the actual \(B\)'s therefore satisfy
\[
 \mathrm{wt}(B)\ge \sum_{r=0}^{Q-1}\min(w_r,n_r-w_r).
\]
This is exact minimization for the *longer-step* equation, and is a lower bound for the full \(D^j\) equation. For dyadic \(j\) there is no relaxation. At \(j=Q-1\) the relaxation omits just the parity of the first \(Q\) bits: consecutive outputs of \(D^{Q-1}\) differ by the \(Q\)-step equation, so the first output fixes all of them. The exact minimum in that case is obtained by selecting the cheaper complement in each lane, then paying the smallest flip surcharge if the prescribed parity is wrong. The finite prime replay uses only the lower bound and does not require that extra adjustment.

If the lane bound is at least \(K-1\), then the binary suffix certifies a full, hole-free next-gap interval at that prefix. In reverse-fold order the suffix ones grow the starting acceptable range \([0,1]\) to contain \([0,K]\), so every earlier reading fits the accumulated interval. Check \(j=0\) from \(\mathrm{wt}(a)\), and \(j=1,\ldots,r-1\) by the lane calculation. This certifies every one of the first \(r\) new apices for arbitrary half-gaps \(\le K\). It does not require all future prefixes to enter the same cutoff at the same time.

## Exact results on three prime prefixes

| Primes including 2 | Last prime | Gap cap | Old binary suffix weight | Certified arbitrary appends |
|---:|---:|---:|---:|---:|
| 1,000 | 7,919 | 34 | 477 | 58 |
| 10,000 | 104,729 | 72 | 4,967 | 275 |
| 100,000 | 1,299,709 | 114 | 50,071 | 1,777 |

For the last row the smallest lane bound at the checked positive widths is 59, above the required 56. At width 1,777 the relaxed lane bound is 36, which means this test stops there, not that any extension fails. The earlier uniform popcount criterion with this budget certifies 511 appends: width 511 would cost \(56(511+512)=57,288\). Retaining the actual Pascal lanes more than triples the certified block.

This does not supply the missing invariant that replenishes the budget after those appends, or prove anything about gaps past the finite certificate. It is a way to combine an actual normalized prime block with an exact modular binary matrix, without assuming a random continuation.

## Replay


```js
function primeEdge(N){
 const flag=new Uint8Array(1500000),p=[];
 for(let i=2;i<flag.length&&p.length<N;i++)if(!flag[i]){
  p.push(i);if(i*i<flag.length)for(let j=i*i;j<flag.length;j+=i)flag[j]=1;
 }
 const a=Int32Array.from(p.slice(2),(x,i)=>(x-p[i+1])/2),K=Math.max(...a),l=a.length;
 let n=l,pre=[],d=0;
 for(;;){
  if(a[0]>1)throw Error('existing left edge');
  let m=0;for(let j=0;j<n;j++)m=Math.max(m,a[j]);
  if(m<=1)break;
  pre.push(a[n-1]);for(let j=0;j<n-1;j++)a[j]=Math.abs(a[j]-a[j+1]);n--;d++;
 }
 const bin=Uint8Array.from({length:n},(_,i)=>a[n-1-i]);
 for(let b=1;b<n;b*=2)for(let i=0;i<n;i++)if(i&b)bin[i]^=bin[i-b];
 return {N,end:p.at(-1),K,bin,depth:d,pre};
}
function foldRun(a,K,limit=3000){
 const n=a.length,next=new Int32Array(n+1);next[n]=n;
 for(let i=n-1;i>=0;i--)next[i]=a[i]?i:next[i+1];
 const w=a.reduce((s,b)=>s+b,0);
 let ming=1e9,k=0,reason=null;
 if(w<K-1)return {k,w};
 for(let j=1;j<=limit;j++){
  let b=0;
  for(let l=0;l<K-1;l++){if(b>=n){b=n+j;break;}b=next[b]+j;}
  if(b>=n){reason={j,b};break;}
  const Q=2**Math.ceil(Math.log2(j)),d=Q-j;
  if(n-b<d){reason={j,b,Q};break;}
  const st=a.slice(b),L=st.length;
  for(let m=1;m<=d;m*=2)if(d&m)for(let i=0;i<L-m;i++)st[i]^=st[i+m];
  const nB=L+j,nC=L-d;
  let val=0;
  for(let l=0;l<Q;l++){
   let x=0,num=0,sum=0;
   for(let i=l;i<nB;i+=Q){sum+=x;num++;if(i<nC)x^=st[i];}
   val+=Math.min(sum,num-sum);
  }
  if(val<K-1){reason={j,b,val};break;}
  ming=Math.min(ming,val); k=j;
 }
 return {w,k:k+1,ming,reason};
}
for(const [N,want] of [[1000,58],[10000,275],[100000,1777]]){
 const {bin,pre,...o}=primeEdge(N),r=foldRun(bin,o.K);
 if(r.k!==want)throw Error('certificate mismatch');
 console.log({...o,...r});
}
```
