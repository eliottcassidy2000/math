# Aligned cube cells alone attain the adaptive Gilbreath bound

The [fixed dyadic prism](https://github.com/eliottcassidy2000/math/blob/6bb71ab5f419f67f16418031c312e53f8f522fba/research/gilbreath-dyadic-comparison-prism-one-error.md) uses only aligned comparisons: at stride 2^j the lower index has bit j zero. These comparisons form the cube Q_m on N=2^m positions. The [concurrent unrestricted adaptive construction](https://github.com/eliottcassidy2000/math/blob/c022388af2a07ac999e333f593df2abfecc07893/research/gilbreath-adaptive-dyadic-tape-exact-overlap-checks_20261215.md) attains N+m with carry-crossing comparisons. For m>=3, **N+m is exact even when carry-crossing comparisons are forbidden, and the strategy need not repeat a cell.** At four positions that restriction matters: the aligned square needs seven adaptive reads, not six. These results learn the mod-four sign tape up to global flip; they impose no arithmetic mismatch on actual primes.

## A matched clean layer replaces the unavailable comparisons

Split the cube into two (m−1)-cubes. Choose the **same** cyclic reflected Gray order in the two layers, and read both Hamiltonian cycles. This costs exactly N comparisons. A wrong cycle read is detected by a nonzero parity of that layer's cycle; at most one layer can fail. Integrating reported reads along the first L−1 edges of each cycle, for L=N/2, gives reconstructed signs relative to each layer's own index-zero vertex.

If both cycles are clean, three distinct cross edges of the prism vote on the relative layer sign. The total is N+3<=N+m, including if one of those three cross reports is false.

If exactly one cycle fails, the lie is already spent. Call its erroneous edge t, numbered 0 through L−1, with L−1 the cycle closer. In that layer the path reconstruction differs from the truth only at indices k>t; a false closing edge creates no discrepancy anywhere on the path. First query the cross edge joining the two index-zero vertices to get the true relative sign. Any subsequent cross edge at index k, after subtracting the clean layer's reconstruction and the marked relative sign, tests exactly t<k. These are arbitrary binary-search thresholds, not carry-crossing chords. At most m−1 further queries recover t, using at most N+m queries altogether.

All comparisons are actual nonwrapping half-gap iterated-difference cells at dyadic stride. The matched cross edge only toggles the highest index bit. Every test uses a new k in a binary search; the clean branch likewise uses three distinct cells.

## Tightness and the four-position exception

There are 2^(N−1) relative tapes. Padding any adaptive decision tree to D questions, each tape has D+1 distinct transcripts with at most one wrong read. The sets must be disjoint. For D=N+m−1 their total exceeds 2^D since D+1=N+m>N=2^m. Thus N+m is necessary even if arbitrary binary questions are allowed.

At m=2 the four allowed aligned edges form a square. Its eight possible cycle readouts are the even four-bit words. The minimax replay below rules out six adaptive named-edge reads, including repeats, by keeping the sets with no lie and with one spent lie. Seven fixed reads suffice by edge multiplicities (1,2,2,2): every nontrivial cut has weight at least three. Thus the extra, nonaligned comparison can save a read at four but is unnecessary at every larger power of two.

The shared mechanism with [adaptive mixing probes](https://github.com/eliottcassidy2000/math/blob/1c348dfdcc733bd3a9d0616dffcb0adb2ed494ed/research/weil-bott-complete-mixing-graph-adaptive-one-error-exact-odd.md) is the threshold search after the lie has been spent. The cut/cycle roles are reversed: a closed layer detects the false parity, then the corresponding clean layer supplies the missing marked reference.

## Replay

Exhaustive tape and fault checks at 8 and 16 signs, followed by square minimax:
```js
function audit(m){
 const L=1<<(m-1),N=2*L,gray=k=>k^(k>>1);let checks=0,worst=0;
 for(let t=0;t<1<<(N-1);t++)for(let lie=0;lie<=N+m;lie++){
  const bit=i=>(t>>i)&1, A=[0,L].map(add=>Array.from({length:L},(_,k)=>add+gray(k)));let used=0;
  const read=(a,b)=>{const x=Math.abs(a-b);if(x&(x-1))throw [a,b];used++;return bit(a)^bit(b)^+(used===lie);};
  const cycle=A.map(S=>S.map((x,k)=>read(x,S[(k+1)%L]))),s=cycle.map(S=>S.reduce((a,b)=>a^b,0));
  const rel=cycle.map(S=>{let a=[0];for(let k=0;k<L-1;k++)a.push(a[k]^S[k]);return a;});
  const cross=k=>read(A[0][k],A[1][k])^rel[0][k]^rel[1][k];
  let g;
  if(!(s[0]|s[1])) g=+(cross(0)+cross(1)+cross(2)>=2);
  else {
   if(s[0]&s[1])throw "two faults";
   g=cross(0);let lo=0,hi=L-1;
   while(lo<hi){const k=Math.ceil((lo+hi)/2);if(cross(k)^g)hi=k-1;else lo=k;}
   for(let k=lo+1;k<L;k++)rel[s[1]?1:0][k]^=1;
  }
  for(let j=0;j<2;j++)for(let k=0;k<L;k++)if((rel[j][k]^(j?g:0))!==(bit(A[0][0])^bit(A[j][k])))throw [m,t,lie,j,k];
  worst=Math.max(worst,used);checks++;
 }
 return {m,checks,worst};
}
console.log(audit(3),audit(4));

function solve(N,es,D){
 const n=2**(N-1),B=es.map(([x,y])=>Array.from({length:n},(_,t)=>t).reduce((s,t)=>s|((((t>>x)^(t>>y))&1)?1n<<BigInt(t):0n),0n)),U=(1n<<BigInt(n))-1n;
 const pop=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
 const P=new Map;
 function f(x,y,d){let z=x|y;if(!(z&(z-1n)))return true;if(!d||pop(x)*(d+1)+pop(y)>2**d)return false;
 const k=[x,y,d].join("|");if(P.has(k))return P.get(k)>=0;
 for(let i=0;i<B.length;i++){const q=B[i];if(f(x&q,(y&q)|(x&~q),d-1)&&f(x&~q,(y&~q)|(x&q),d-1)){P.set(k,i);return true;}}
 P.set(k,-1);return false;}
 return {ok:f(U,0n,D),states:P.size};}
console.log(solve(4,[[0,1],[1,3],[3,2],[2,0]],6),solve(4,[[0,1],[1,3],[3,2],[2,0]],7));
```
