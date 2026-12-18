# A residue flip has a sharp Sierpiński mass budget across endpoints

Use the [sharp one-endpoint Pascal bound](https://github.com/eliottcassidy2000/abstract-structures/blob/9176cdab8bda06c7678592571878c5619867cec1/abstract-concepts/gilbreath-shiu-prime-runs-punctured-pascal-driver-mass.md). Let a true mod-4 flip follow $L$ same-residue gaps of consecutive odd primes. Label endpoints by $t=0,1,\ldots$ starting at the flip; label driver half-heights by right-diagonal depth $j=0,1,\ldots$. Choose $2^d\le2^s\le L+1$. In the rectangular bank of $2^d$ endpoints and first $2^s$ rows the total number of odd entries is at least
```
2^(s-d) 3^d.
```
This is **jointly sharp** for the parity-input model, not merely a bound obtained from unrelated per-column examples.

At endpoint $t$ the sharp lower bound is $2^{s-\mathrm{popcount}(t)}$. There are $\binom d w$ endpoints with lower bound $2^{s-w}$. Summing gives the asserted number; equivalently for each of the $d$ low-bit pairs $(t_i,j_i)$ the Sierpiński condition $t\subseteq j$ leaves three possibilities. The remaining row bits have two choices. Choosing a single nonzero gap parity at the flip and all other gap parities zero attains the entire rectangle at once. This is permitted in the binary model; no arbitrary simultaneous prime residue pattern is being assumed. Under that tape, appending the additional triangular rows through $2^s+t-1$ when $L=2^s-1$ adds no odd entries, since the low address is then $<t$ and cannot contain $t$.

For $T=2^d$ endpoints and $N=2^s$ available rows the average guaranteed driver mass is $N/T^{\log_2(4/3)}$, not the worst-endpoint $N/T$. At least half the endpoints individually get $N/\sqrt T$, because at least half the binary addresses have Hamming weight at most $d/2$. Integer mass dominates odd count. These estimates concern actual endpoints after genuine long runs, using the existing flip theorem, but do not assert that these are typical consecutive primes.

## Remaining mass can protect a prefix

If $d<s$, the upper half of the rows has at least $2^{s-1-w}$ odd entries on any endpoint of address weight $w$. Indeed every known coefficient after $t$ is zero in the indexed window, so Pascal reduction depends only on row bits used by the low $d$ coordinates; equivalently the upper half repeats the lower half. If every first-half driver at that endpoint has height at most a known common cap $H$, then every such driver satisfies the [reverse inequality](https://github.com/eliottcassidy2000/math/blob/334a33db99667861fe35cf8c0c80e62a15134687/research/gilbreath-reverse-complete-driver-sharp-terminal-aperture.md) whenever $2^{s-1-w}\ge H-1$. This certifies the whole first half at every qualifying endpoint, using no integer height readings in the second half. It leaves the genuine early height cap and full remaining tail as separate arithmetic tasks.

At the published flip 241781, take $d=s=3$. The guaranteed number of odd cells is 27; direct folds give 37, in endpoint order `(8,4,4,2,4,6,4,5)`. The first 13 entries at that flip are all odd. Their 12 known successor counts alone already certify the first 12 reverse inequalities, including the height 11 at depth 1; the certificate stops before depth 12.

The Boolean carrier is the same cube used in the [tournament digit-one degree law](https://github.com/eliottcassidy2000/math/blob/3c3a18ed2781b76446a3ef83ba88103252eec476/01-canon/theorems/THM-478-digit-one-degree-law.md). Here a named inclusion order, not a total degree, gives the exact population of the eight-by-eight rectangle. A count of odd cells is still not a height or sign ledger.

```js
const K=242000,S=new Uint8Array(K+1).fill(1);S[0]=S[1]=0;
for(let p=2;p*p<=K;p++)if(S[p])for(let n=p*p;n<=K;n+=p)S[n]=0;
const P=[];for(let p=3;p<=K;p+=2)if(S[p])P.push(p);
const i=P.indexOf(241781);
if((P[i]-P[i-1])%4!==2)throw Error("not a flip");
for(let j=1;j<=12;j++)if((P[i-j]-P[i-j-1])%4)throw Error(j);
function right(t,n){
 let A=Array.from({length:n},(_,j)=>(P[i+t-j]-P[i+t-j-1])/2),D=[];
 while(A.length){D.push(A[0]);A=A.slice(0,-1).map((x,j)=>Math.abs(x-A[j+1]));}
 return D;
}
const counts=Array.from({length:8},(_,t)=>right(t,8).filter(x=>x%2).length);
if(String(counts)!=="8,4,4,2,4,6,4,5")throw Error(counts);
const D=right(0,13);
if(D.some(x=>x%2!==1)||D.slice(0,12).some((x,j)=>x>13-j)||D[12]<=1)throw Error(D);
```
