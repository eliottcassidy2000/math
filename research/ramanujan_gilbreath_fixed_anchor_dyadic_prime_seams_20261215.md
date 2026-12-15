# Fixed-anchor Pascal gaps as exact dyadic prime-residue seams

Let $p_0,p_1,\ldots=3,5,7,\ldots$ be the consecutive odd primes, let $u_i=(p_i-1)/2\bmod 2$, and define $Q(t)=\bigoplus_{i\subseteq t}u_i$, where subset denotes binary submask. This is the raw anchor at 3; positive-row folds shift the time argument, as in the [all-anchor analysis](https://github.com/eliottcassidy2000/math/blob/5c8572819a98f4736b61611399380459c42d1429/research/gilbreath_shiu_runs_all_anchor_gap_countermodels_and_dyadic_clocks.md).

## A block criterion that uses the actual prime ranks

For $B=2^b$, $k\ge 0$ and $0\le r<B$, put
$
W_k(i)=\bigoplus_{j\subseteq k} u_{Bj+i},\qquad 0\le i<B .
$
Lucas digit separation gives $Q(Bk+r)=\bigoplus_{i\subseteq r}W_k(i)$. The square Pascal transform restricted to the first $R\le B$ coordinates is triangular with ones on the diagonal. Consequently **the first $R$ times in the aligned block are all zero iff the first $R$ raw columns $W_k(i)$ are zero**, and the first nonzero index is identical on the two sides. At a power-of-two block index $k$, this is equality of two length-$R$ prime-residue strings, starting at prime ranks 0 and $Bk$.

The read cost is exact in the raw individual-bit model with no arithmetic promises: the $R$ columns are disjoint and each has (2^{\operatorname{popcount}$k$}) bits. On an all-zero instance every one of these bits must be read, even adaptively, since flipping one unread bit changes the verdict. If the head is trusted, subtract $R$ reads. This is not a claim about bit-query lower bounds when the full prime sequence is already available.

## Actual-prime fixture

The 2,204,261 odd primes below 36,000,000 give exactly one zero run of length 24 and none longer in that prefix. The run is $Q(1451840),\ldots,Q(1451863)$; both neighboring entries are 1. For $B=64$ this is $k=22685=\mathtt{0x589d}$: 256 rank blocks contribute; their column XOR begins with 24 zeros then a 1. The odd prime at zero-based rank 1,451,840 is 23,060,473. Thus any assertion that every 24 consecutive raw Pascal times hits a 1 is false for the genuine prime tape (and for any fixed time-shift that starts before this run).

This is a finite witness, not evidence by itself that the maximal gap is unbounded. To show unboundedness it suffices to find all-zero aligned prefixes of unbounded length as $B$ grows; conversely every long zero run contains an aligned dyadic sub-block of length at least a quarter of the run length. Thus the precise arithmetic target can equivalently be the full-block criterion $W_k=0$ at arbitrarily large dyadic $B$, not just long runs of equal raw residues. A positive bound would follow from finding some fixed $B$ with no all-zero full blocks (then a zero run has length at most $2B-2$).

## Why even consecutive-prime realization does not close the argument

Conditional on Dickson, any prescribed finite mod-4 word occurs in consecutive primes with a moving starting rank. To see this, take its length $L$, and choose distinct increasing positive offsets $h_i$ simultaneously in the prescribed odd classes modulo 4 and (0\) modulo every odd prime (le L) (CRT). The offset tuple is admissible: a small odd prime sees one residue, and a prime $>L$ sees at most $L$. For each unselected intermediate offset $h$ assign a distinct prime $q_h$ larger than the span and $L$, forcing $x+h\equiv0\pmod{q_h}$. These assigned primes never kill a selected offset. Impose also $x\equiv0\pmod4$. On the resulting progression the selected linear forms have no fixed prime divisor, and Dickson makes all of them prime infinitely often; for sufficiently large $x$, the intermediate terms are composite. An inverted finite Pascal output word can therefore likewise be realized at a moving anchor, conditionally. This supplies no alignment of absolute prime ranks (in particular no control of $Bk$), and so cannot substitute for the fixed-anchor seam above. The unconditional [consecutive-primes-in-tuples theorem](https://arxiv.org/abs/1311.7003) gives a consecutive subtuple, not every chosen member of an arbitrary prescribed tuple.

## Replay (Node.js)

~~~js
const N=36000000, composite=new Uint8Array(N), p=[];
for(let i=2;i<N;i++) if(!composite[i]){
  if(i>2) p.push(i);
  if(i*i<N) for(let j=i*i;j<N;j+=i) composite[j]=1;
}
const q=Uint8Array.from(p,x=>(x>>1)&1);
for(let d=1;d<q.length;d*=2)
  for(let i=0;i<q.length;i++) if(i&d) q[i]^=q[i^d];
let run=0, best=0, starts=[];
for(let i=0;i<=q.length;i++){
  if(i<q.length&&!q[i]) {run++; continue;}
  if(run>best) {best=run; starts=[];}
  if(run===best) starts.push(i-run);
  run=0;
}
const t=1451840, k=t/64;
function column(i){
  let x=0;
  for(let j=k;;j=(j-1)&k){x^=(p[64*j+i]>>1)&1;if(!j)return x;}
}
if(p.length!==2204261||p[t]!==23060473||best!==24||starts.join()!==String(t)
   ||q[t-1]!==1||q[t+24]!==1||column(24)!==1
   ||Array.from({length:24},(_,i)=>column(i)).some(Boolean))throw Error('fixture');
console.log({best, starts});
~~~
