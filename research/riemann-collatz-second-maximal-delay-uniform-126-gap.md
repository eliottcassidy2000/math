# Second-to-maximal automatic Collatz delay and a 126-value forbidden window

**Proved**, plus an exact finite local certificate valid uniformly over all larger state budgets. Let N=2^(m-2), and consider normalized binary MSB DFAO parity tapes of positive integer starts in the alternating-tail basin. For m>=6, exactly two seeds have first entry time T=N-1 into {1,2}, namely 2^N and (2^N-1)/3. Moreover, for m>=11 no seed has T=N-d for any d=2,...,127. Smaller uniform exclusions are d=2..7 for m>=7, 2..15 for m>=8, 2..31 for m>=9, and 2..63 for m>=10. These are not empirical extrapolations across budgets, but finite restricted suffix-window checks after a structural state count. No assertion about nonperiodic tapes.

## Exact two seeds at delay N-1

Use the longest-exception argument from [maximal-delay chain](https://github.com/eliottcassidy2000/math/blob/67cf8c3391edbdfa11fc6957d9f7625c821123b6/research/riemann-collatz-maximal-delay-forced-chain-and-18-state-resonance.md). Put c=m-3. Last wrong address N-2 is 1^c0. Along its path we exhaust m states: normalized initial I, c transient states s_1,...,s_c, and two persistent states A_0,A_1 selected by final digit. Since T=N-1 is odd and x_T=2, the eventual phase is complementary to the final digit, so A_0 outputs one, A_1 zero. The last path's 0 edge goes to A_1 (wrong zero at even address), and its 1 edge also goes to A_1 (correct zero at odd address N-1). Every other edge between transient states must go forward, because any backward edge would make a transient state pumpable.

If some 0 edge skips, choose the largest skip index l<c and put k=c-l. The first affected dyadic block in descending addresses has top n=N-1-2^k and length 2^k. All higher bits before entry were zero, so its entering height is y=2^(2^k). Because the skip reaches the persistent phase before the last bit, the reverse block alternates 0,1. A pair takes y to (4y-1)/3, fixed point 1. The required precision for r pairs is 3^r|y-1, whereas v3(2^(2^k)-1)=1. Thus k>=2 fails. At k=1, the actual inverse heights at addresses N-2,N-3,N-4 are 4,8,5. Address N-5 is odd, hence zero regardless of any skip at s_(c-2), and height becomes 10. Address N-6 must be zero because 10 is 1 mod3; this forces the 0 edge from s_(c-2) not to skip. Address N-6 then gives 20, and N-7 gives 40. The assumed skip at s_(c-1) forces a one at N-8, impossible from 40. Here c>=3 guarantees these named states exist. Thus both transitions of every transient state agree, and the tape is constant on binary-length blocks up to the upper half (which has all zeros).

Suppose l>=1 is the highest one-output length block. Its entering y=2^(N-2^l) has even exponent, so y+1 is 2 mod3 and no odd inverse is legal. Thus all positive addresses before T are zero. At address0 either the even inverse gives 2^N or odd inverse gives (2^N-1)/3. Both are valid and have explicit m-state automata (the latter changes only the initial output).

## Uniform finite suffix window

Write W=2^k, k>=4. Assume m>=k+3 and 2<=d<W/2. The highest wrong address N-d-1 has binary length m-2. Its first m-2-k bits are all ones (nonempty). Fix that prefix; its suffix window consists of the final W addresses N-W,...,N-1. Along the remaining k bits of the highest wrong address, we know exactly k transient states, the first being the state reached by the fixed prefix. The last edge enters the persistent state with output zero. Every transient edge goes forward among these k states or into the two persistent states. No earlier transient state is reachable from this window: the edge and path back to the state would make a repeated-state cycle. The persistent phase is selected by the last digit since W and N are even.

Therefore all possible behavior in this marked window is covered by a finite search with k local transient states (not m), two digit states, forced edges along the local last wrong word, and arbitrary legal remaining forward transitions and outputs. For addresses >=W-d require the exact true alternating phase. Starting at x_T=2, invert lower addresses in descending order, rejecting any nonintegral inverse. Lazily branch only when the named state or edge has not yet been fixed. If no leaf survives, no global positive physical tape can realize that delay for ANY m>=k+3.

Exact node counts for d=2,...,2^(k-1)-1:
k=4: 516, k=5: 4144, k=6: 44731, k=7: 734655, k=8: 17190462. Zero survivors in every case. The resulting 126-value gap for m>=11 is uniform independent of m, even though the global time N can be doubly exponential relative to a compact state description. The data suggest a larger recursive gap proportional to N, still open.

```js
function local(k,d){
 const W=2**k,T=W-d,a=T&1,Z=k,O=k+1;
 let delta=Array.from({length:k+2},()=>[-1,-1]),
     out=Array(k+2).fill(-1),nodes=0,alive=0;
 delta[Z]=delta[O]=[Z,O];out[Z]=a;out[O]=1-a;
 const w=(T-1).toString(2).padStart(k,"0");
 for(let i=0;i<k;i++)delta[i][+w[i]]=i===k-1?Z+a:i+1;
 function read(n,x){
  if(alive)return;nodes++;
  if(n<0){alive=1;return}
  let bits=n.toString(2).padStart(k,"0");
  function walk(s,i){
   if(alive)return;
   if(i===k){
    let t=out[s];
    if(n>=T){
     let b=(n^a)&1;
     if(t>=0){if(t===b)read(n-1,x)}
     else{out[s]=b;read(n-1,x);out[s]=-1}
     return
    }
    if(t>=0){step(t);return}
    out[s]=0;step(0);
    if((2n*x-1n)%3n===0n){out[s]=1;step(1)}
    out[s]=-1;return
   }
   let b=+bits[i];
   if(delta[s][b]>=0){walk(delta[s][b],i+1);return}
   for(let t=s+1;t<=O;t++){delta[s][b]=t;walk(t,i+1)}
   delta[s][b]=-1
  }
  function step(t){
   if(!t)read(n-1,2n*x);
   else if((2n*x-1n)%3n===0n)read(n-1,(2n*x-1n)/3n)
  }
  walk(0,0)
 }
 read(W-1,2n);return {alive,nodes}
}
for(let k=4;k<=8;k++){
 let nodes=0,alive=[];
 for(let d=2;d<2**(k-1);d++){
  const r=local(k,d);nodes+=r.nodes;if(r.alive)alive.push(d)
 }
 console.log(k,nodes,alive)
}
```

## Cross-archive mechanisms

* [July LRC14 heavy-phase cells and owner-switch skeletons](https://github.com/eliottcassidy2000/math/blob/c8c8685f0e41efaa28c5cfb9c99fc2af4aa97629/07-reflections/lrc14-the-missing-state-is-heavy-phase-cells-and-owner-switch-skeletons-codex-S10.md): keeping the chosen phase and its exact continuation kernel rather than only topology is essential. Our fixed prefix selects a literal subgraph of the DFAO; the integer inverse gates enforce physical continuation.
* [998001 proof-transfer workshop](https://github.com/eliottcassidy2000/math/blob/c8c8685f0e41efaa28c5cfb9c99fc2af4aa97629/05-knowledge/results/decimal_998001_proof_transfer_workshop_20261209/WORKSHOP.md): feed a forced support word back into the original graph before claiming feasibility. Here the terminal bad address forces the entire transient spine, making a uniform local certificate possible.
* [Gilbreath dyadic window-order barrier](https://github.com/eliottcassidy2000/math/blob/c8c8685f0e41efaa28c5cfb9c99fc2af4aa97629/research/gilbreath-linear-window-order-barrier-at-dyadic-depth.md): pooled word counts miss lagged order. The present local block retains all named suffixes and their actual arithmetic in reverse, not a histogram.

## Correction to earlier resonance statement

Weil's modular compiler correctly observed that for m=18 mod18 the four-odd-block selection is legal but the optional address-one odd move also needs v3(2^(N-7)+1)>=5. The count is four at m=36 rather than five. Corrected the earlier note on [main](https://github.com/eliottcassidy2000/math/commit/c4de0c71683da622d80da48f7179ee5010f41163). The exact first count five at m=18 and the entire forced-chain theorem are unchanged.
