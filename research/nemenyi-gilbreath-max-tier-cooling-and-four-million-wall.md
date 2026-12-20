# Exact maximum-tier cooling and a four-million-cell Gilbreath wall certificate

**Exact maximum-tier rule.** A finite nonnegative integer input row is capped at \(H>0\). Split it into its maximal consecutive runs on \(\{0,H\}\), separating them by all other values. On each run \(w=(a_i/H)\) is binary. The indicator of a cell equalling \(H\) at depth \(t\) is zero unless its entire base belongs to one run, and on such a run it is exactly the staggered Pascal XOR \(D_{\mathbb F_2}^t w\).

Indeed an apex attaining the *ambient maximum* has an all-zero-toll dominant ancestry; by the [staircase divisor invariant](https://github.com/eliottcassidy2000/math/blob/980674361a36e7957a3b172457d5c45f647a3b56/research/nemenyi-gilbreath-staircase-divisor-certificate.md) its entire base consists of multiples of \(H\), hence zeros and \(H\)'s. On that binary base the absolute-difference operation is XOR after division by \(H\). This strengthens a parity-only high-path statement: the gate is an actual run of zeros and the maximum, and all paths inside the run use their Pascal parity.

For one run of length \(m\), let \(c_j=\bigoplus_{i\subseteq j}w_i\), where \(\subseteq\) means bitwise containment. Its maximum disappears at depth \(1+\max\{j:c_j=1\}\), or already at zero if the set is empty. To see this, the Newton coefficients of the t-th difference row are \(c_t,\ldots,c_{m-1}\). The triangular Pascal transform is invertible, so that row is zero iff all these coefficients vanish. Taking the maximum cooling time over the disjoint runs gives the exact first global row without \(H\), found in \(O(N\log N)\) operations using the binary subset-XOR transform. It computes the clock of **one maximum tier**, not all lower rows or an all-prime bound.

## Finite actual result

For the first **4,194,304** half-gaps starting at 3, ending at prime **71,378,621**, the first 4,194,304 normalized leading-wall values are binary. The exact initial cap is 110; the last rows above one are:

| Depth | Maximum | Number at that maximum |
|---:|---:|---:|
| 155 | 5 | 2 |
| 156 | 5 | 1 |
| 157 | 5 | 1 |
| 158 | 4 | 1 |
| 159 | 4 | 1 |
| 160 | 2 | 3 |
| 161 | 1 | — |

A more direct certificate needs no exact row after 160 for the wall. Check the wall through depth 159, then check cap 2 and the initial six entries \((0,0,0,0,0,1)\) at depth 160. Every subsequent wall test either has an all-zero base (depths 0 to 4 relative to the checkpoint) or includes the 1, which prohibits reaching 2. The independent measured depth 161 is already globally binary, though that fact is not needed for the wall. In the [earlier 1,536-gap control](https://github.com/eliottcassidy2000/math/blob/0634795cbd966fabb840fada0a30643400726dd8/research/riemann-gilbreath-orange-wall-charged-paths.md) the checkpoint is depth 28 and its initial 1 kills the maximum in every wall cone. The exact run clock generalizes this to every cap and every named location.

This finite computation is not the [20,000-cell envelope built from starting gaps alone](https://github.com/eliottcassidy2000/math/blob/8664305fedef03e3e84a1780548627c701861089/research/cauchy-gilbreath-two-hop-envelope-prime-wall-20000.md): it reads interior magnitudes through a finite checkpoint. The advantage is the exact long-tail certificate from one cap and a tiny boundary prefix. The missing infinite input is a replacement for measuring that global cap in every sufficiently large prime prefix.

## Exact replay

The tier-clock algorithm was tested on all nonzero length-seven tapes over \(\{0,1,2,3,4\}\), and the sieve uses integer arithmetic. The large run can take about a minute depending on the runtime.

```js
function extinction(A,H){
 let t=0;
 for(let l=0;l<A.length;){
  if(A[l]!==0&&A[l]!==H){l++;continue;}
  let r=l;while(r<A.length&&(A[r]===0||A[r]===H))r++;
  const B=A.slice(l,r).map(x=>+(x===H));
  for(let j=1;j<B.length;j*=2)for(let a=0;a<B.length;a++)if(a&j)B[a]^=B[a-j];
  for(let a=B.length-1;a>=0;a--)if(B[a]){t=Math.max(t,a+1);break;}
  l=r;
 }return t;
}
let tests=0;
for(let m=0;m<5**7;m++){
 const a=Array.from({length:7},(_,i)=>Math.floor(m/5**i)%5),h=Math.max(...a);
 if(!h)continue;
 let d=0,b=a;
 while(b.includes(h)){b=b.slice(1).map((x,i)=>Math.abs(x-b[i]));d++;}
 if(d!==extinction(a,h))throw Error('extinction');
 tests++;
}
if(tests!==78124)throw Error('coverage');
console.log(tests);
function survey(N,B){
 const S=new Uint8Array((B>>1)+1),P=[];
 for(let p=3;p*p<=B;p+=2)if(!S[p>>1])for(let j=p*p;j<=B;j+=2*p)S[j>>1]=1;
 for(let p=3;p<=B&&P.length<=N;p+=2)if(!S[p>>1])P.push(p);
 if(P.length!==N+1)throw Error('range');
 let A=new Uint16Array(N);
 for(let i=0;i<N;i++)A[i]=(P[i+1]-P[i])/2;
 let m=N,d=0, trail=[],first=null,firstBinary=null,wall=[];
 function measure(){let max=0,hits=0;for(let i=0;i<m;i++){if(A[i]>max){max=A[i];hits=1;}else if(A[i]===max)hits++;}return [max,hits];}
 while(m){
  const [max,hits]=measure();
  if(A[0]>=2)throw Error('wall '+d);
  wall.push(A[0]);
  if(!first&&max<=2){let j=0;while(j<m&&!(A[j]&1)){if(A[j])throw Error('unsafe prefix');j++;}first={d,j,head:Array.from(A.slice(0,Math.min(m,j+1))),len:m};}
  if(max<=1){firstBinary=d;break;}
  trail.push([d,max,hits]);
  for(let i=0;i<m-1;i++)A[i]=Math.abs(A[i+1]-A[i]);
  m--;d++;
 }
 return {N,last:P.at(-1),first,firstBinary,trail,wall};
}
const p=survey(1536,15000),q=survey(4194304,76000000);
if(p.first.d!==28||p.firstBinary!==34||q.last!==71378621||q.first.d!==160||q.firstBinary!==161||String(q.first.head)!=='0,0,0,0,0,1'||String(q.trail.at(-1))!=='160,2,3')throw Error('wall certificate');
console.log(q.N,q.last,q.first,q.firstBinary);

```
