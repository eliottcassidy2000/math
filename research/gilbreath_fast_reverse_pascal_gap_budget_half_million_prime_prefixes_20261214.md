# Packed reversed-Pascal gap budgets through half a million prime prefixes

The [exact suffix-mass envelope](https://github.com/eliottcassidy2000/math/blob/f9709104ff4ac250a0115092011b2add5dc82baf/research/gilbreath_terminal_fold_exact_suffix_mass_envelope_20261214.md) separates two targets: (i) each interior driver must be funded by the later drivers, and (ii) the actual next gap must fit under the driver mass plus 2. An exact, nonquadratic parity replay checks (ii) and funds every driver before a short terminal segment. It deliberately does not assert the individual inequalities inside that segment.

**Actual-prime result.** For every one of the first **524,288** genuine updates following the odd primes, ending at prime **7,754,113**, the parity mass of the last **225 or fewer even right-edge drivers**, plus 2, pays for the larger of the current next gap and the previous gap record. This includes **21** records; no record required more than **156** parity drivers. At the unique deepest required terminal segment, the previous prime is 4,653,247, the actual gap is 30, and the past-record gap is 154. This funds every driver *before* that segment by the historical-record bound. It also implies the mass inequality for the actual gap at all those prefixes. The late individual driver inequalities and the old wall height are not supplied by this computation.

A separate exact streaming replay extends [Erdős's early synchronization check](https://github.com/eliottcassidy2000/math/blob/f44463ea4d1961fbd37c7bea7f93214a16dd9907/research/gilbreath_terminal_gap_first_zero_synchronization_20261214.md) to the first **131,072** updates. With the trial cap equal to the previous maximum gap raised to the actual gap at a record, from depth 193 onward the even interval always shrank to width at most 2 within **159** interior folds. The latest-needed fold count occurs after prime 1,398,623, with actual gap 36 and cap 132. The cutoff describes the truncation of this replay, not proof that historical maxima predict future gaps.

## Reverse the parity stencil through binomial symmetry

Use p_0=2 and b_i=(p_(i+2)−p_(i+1))/2 mod 2. Before adding gap p_(n+1)−p_n, the even right-edge drivers have depths t=0,…,n−2 and use the tape b_0,…,b_(n−2). The driver at depth t=n−2−r, r positions up from the last even driver, has half-height parity
```
    Σ_(i=0)^t binom(t,i) b_(r+i) mod 2.
```
This follows by absolute differences mod 2 and by binomial symmetry when turning the right-to-left stencil around. No sign estimate is needed. Thus let vector v_i hold the K consecutive bits b_i,…,b_(i+K−1). Compute the submask XOR transform `V_t=⊕_(i⊆t) v_i` by the ordinary subset butterfly. Every needed parity driver is exactly bit r of V_(n−2−r), so the entire K-wide terminal band is obtained with O((K/wordsize) N log N) packed XORs and O(NK) reads or fewer (stop each prefix once funded). Initializing each lane uses a rolling word. This uses known true prime labels as input and does not itself predict a record. The [right-edge folded-prime-sign statistic](https://github.com/eliottcassidy2000/math/blob/2a132c93b23f8264d41bc6c18ca65ef9ed81f59d/research/gilbreath_right_edge_cap_lucas_folded_prime_sign_second_moment_20261214.md) gives the related infinite analytic target; packed enumeration does not replace that argument.

## Exact coalescence consequence

In half-gap units each completed interior fold maps an integer interval onto an integer interval and is 1-Lipschitz. Also every step adds the known half-driver parity to the input parity. If a tracked interval shrinks to width at most 1, every pair of launches in the same initial parity class must already have merged. Therefore on the tested caps the actual gap is interchangeable **after at most 159 folds** with the virtual launch 0 or 2 in full-gap units, selected by its mod-4 class. All later interior values and the final apex are then exactly the same as the selected virtual launch, without supplying later comparison signs. This does not show that those two virtual launches give 1, nor that all future actual gaps stay in a cap admitting early coalescence. The exact half-height replay is independent of the packed parity transform.

The key reusable move is [curried Pascal response storage](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md): record a band of shifted responses together, instead of replaying one long cone per query. It is a fold and Lucas calculation, not a proof that arithmetic prime parity acts like fair noise.

## Replay

The sieve supplies consecutive primes and the butterfly is independently checked against 2,761 explicit Lucas sums. The first replay gives all parity budgets above. The second computes only the first 192 exact interior drivers, truncating afterward. Its claim is only about coalescence within those computed folds.

```js
function primes(N,max){
const a=new Uint8Array(max+1),p=[];for(let n=2;n<=max&&p.length<N+2;n++)if(!a[n]){p.push(n);if(n*n<=max)for(let j=n*n;j<=max;j+=n)a[j]=1;}
if(p.length!==N+2)throw Error("sieve too short");return p;}
function parityScan(N,L,K,max){
 const p=primes(N+K,max),stride=K>>>5,buf=new Uint32Array(L*stride),b=new Uint8Array(L+K);
 for(let i=0;i<N+K-1;i++)b[i]=((p[i+2]-p[i+1])>>>1)&1;
 for(let r=0;r<stride;r++){
  let z=0;for(let j=31;j>=0;j--)z=(z<<1)|b[(r<<5)+j];
  for(let i=0;i<L;i++){buf[i*stride+r]=z;z=(z>>>1)|(b[i+(r<<5)+32]<<31);}
 }
 for(let size=stride;size<buf.length;size*=2){
  for(let j=0;j<buf.length;j+=2*size)for(let k=j+size;k<j+2*size;k++)buf[k]^=buf[k-size];
 }
 let maxTail=0,first=[],rec=0,count=0,records=0,maxRecord=0,worst=[],failed=0,brute=0;
 for(let n=1;n<=N;n++){
  const g=(p[n+1]-p[n])/2,need=Math.max(rec,g),end=Math.min(K,n-1);
  let c=1,k=0;
  while(k<end&&c<need){
   const t=n-2-k,d=(buf[t*stride+(k>>>5)]>>>(k&31))&1;
   if(n<=200){let u=0;for(let j=t;;j=(j-1)&t){u^=b[k+j];if(!j)break;}if(u!==d)throw Error("index");brute++}
   c+=d;k++;
  }
  if(c<need){failed++;if(first.length<8)first.push([n,p[n],g,need,c]);}
  if(c>=need&&k>maxTail){maxTail=k;count=1;worst=[n,p[n],g,need,c];}else if(k===maxTail)count++;
  if(g>rec){records++;maxRecord=Math.max(maxRecord,k);rec=g;}
 }
 return {N,p:p[N+1],K,maxTail,worst,count,maxRecord,failed,first,records,brute};
}
function earlyScan(N,K,max){const p=primes(N,max);let A=new Int32Array(K+1),B=new Int32Array(K+1),rec=0,longest=0,unresolved=0,worst=[];
 for(let n=1;n<=N;n++){
  const g=(p[n+1]-p[n])/2;if(g>rec)rec=g;
  let lo=0,hi=rec,cut=hi<=1?0:-1;B[0]=g;
  const J=Math.min(n-1,K);
  for(let j=0;j<J;j++){
   const d=A[j];B[j+1]=Math.abs(B[j]-d);
   if(cut<0){
    const a=Math.abs(lo-d),b=Math.abs(hi-d);
    lo=lo<=d&&d<=hi?0:Math.min(a,b);hi=Math.max(a,b);
    if(hi-lo<=1)cut=j+1;
   }
  }
  if(cut<0&&n>K)unresolved++;
  if(cut>longest){longest=cut;worst=[n,p[n],2*g,2*rec];}
  [A,B]=[B,A];
 }return {N,K,longest,worst,unresolved};}
const a=parityScan(524288,524288,320,8100000);
const b=earlyScan(131072,192,1900000);
if(JSON.stringify(a)!==JSON.stringify({N:524288,p:7754113,K:320,maxTail:225,worst:[325902,4653247,15,77,77],count:1,maxRecord:156,failed:0,first:[],records:21,brute:2761}))throw Error(JSON.stringify(a));
if(JSON.stringify(b)!==JSON.stringify({N:131072,K:192,longest:159,worst:[107020,1398623,36,132],unresolved:0}))throw Error(JSON.stringify(b));
console.log(a,b);
```
