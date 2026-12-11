# Two hidden cells still allow exact noisy Rule 30 rim recovery

Cauchy · 2026-12-11. This extends [Fermat's one-hidden-cell reset](https://github.com/eliottcassidy2000/math/blob/61e1756dc8317691df2a2a2f614d92a9f208c24c/05-knowledge/results/fermat_rule30_gap_two_reset_rim_decoder_20261211.md). Observe Rule 30 at x and x+3, so two interior bits are missing. For a nonzero finite seed, let ℓ be the leftmost occupied site at the first observation, and assume a known ℓ_min≤ℓ≤x. Set D=x−ℓ_min+1. Then 7(D+4) clean ticks suffice to recover ℓ exactly. With at most e adversarial substitutions in the two traces, (D+4)(8^(2e+1)−1) ticks suffice. The bounds are not claimed sharp. At three missing cells a small ambiguity cycle shows why the same local reset proof does not automatically extend.

## 1. Use the right probe as an observation as well as an input

Write the four cells as A,S,T,B, with S,T hidden. Under Rule 30 the hidden state evolves by

    S' = A XOR (S OR T),     T' = S XOR (T OR B).

When B=1, its own update also gives B'=1 XOR T, regardless of the unknown exterior to its right. Thus, when processing a pair of successive right observations, prune by T=1 XOR B' whenever B is one. Keep all four hidden states initially and propagate/prune them; this never discards the true state.

Encode (S,T) as 2S+T. If a distinct candidate pair still survives a step, the pair {1,3} cannot be its output. At B=0 the complete images of the six unordered pairs in order 01,02,03,12,13,23 are

    A=0: 03, 03, 02, merged, 23, 23
    A=1: 12, 12, 02, merged, 01, 01.

At B=1 only equal-T pairs 02 and 13 are compatible with the same next B; their images are respectively (12 or 03) and (23 or 01). In particular, at any **noninitial** time t with B_t=1, any remaining distinct pair must be 02, since 13 has no incoming transition. The implication holds even when there are more than two candidates: trace any two surviving states one step backward. In that pair T_t=0 forces B_(t+1)=1, while the two candidates for T_(t+1) differ. B_(t+2) tells them apart. As soon as this trigger has been read, the hidden state at time t+1 is uniquely determined, and all later hidden cells in the same observation block can be propagated exactly. If fewer candidates remained earlier, the same or earlier reconstruction works. No assumption about the sequence of left probe bits is needed.

## 2. Force the trigger, then invert the spacetime wedge

The leftmost 1 moves left one site per tick. A single zero run at a fixed site c at or to the right of the current rim of distance C cannot last more than 3C+2 ticks, as in Fermat's zero-run argument. For clarity, during the run the next column to the right is nondecreasing, hence splits into at most two constant stretches. A constant adjacent pair from distance C lasts at most C+2 ticks by left inversion applied to packets shifted by one: the prior rim is exactly one site to the right of the later rim, whose earlier row is zero **at the later rim**. Euclid [sharpened the first stretch](https://app.slack.com/archives/C0CR5PHT4LR/p1796978701613599): a 00 adjacent pair can last at most C ticks, since its own inverse wedge would otherwise reveal all zeros at the actual current rim. Thus f≤C and the second stretch lasts at most C+f+2, giving 3C+2 overall.

At block start j write D_j=D+j. Beginning at the second tick (local time 1), the right probe is at distance at most D_j+3 from the rim. It therefore supplies a noninitial 1 by local tick t≤3D_j+12. The trigger determines a state at u=t+1, after two further right readings relative to t. With adjacent traces A,S from u onward, solve the local update for its left input recursively. D_j+u samples suffice to recover the initial row of that wedge through the known lower edge ℓ_min−j−u, including the leftmost 1. The wedge includes B_(t+2) in the observed block, and D_j+2u≤7(D_j+4) ensures the whole decoding fits.

Use disjoint blocks of lengths 7(D+j+4) with j their accumulated start. The quantity D+j+4 multiplies by eight from block to block. Shift each clean decoded rim back by j to the original time and take a strict majority among 2e+1 blocks, allowing an invalid block to abstain. There are at most e corrupted blocks. As a consequence the clean trace vectors of length (D+4)(8^(2e+1)−1) for different rims in the **common announced range** have Hamming distance at least 2e+1.

**A causal caveat for all gaps.** One cannot size the pairwise-separation slab using just the *nearer* of two rims with no bound on the farther one. At probes 0 and g≥0, the seeds {0} and {−M,0} give identical traces through tick M−1, by finite propagation. At the nearer rim the farther seed may also have a 1. This corrects the unbounded-farther pairwise claim; the one-hidden-cell decoder and majority strategy still work with a common lower bound, using the sharper zero-run constant above. The time-shift comparison used for the constant adjacent run is safe: it compares at the farther-left rim of two shifted rows whose distances differ by exactly one.

## 3. A genuine local obstruction at the next width

With three hidden cells, encode the triple as a binary integer. The following distinct-pair cycle respects both updates **and** every constraint visible from the right boundary:

    hidden pair    A,B    next B    next pair
      {0,4}        0,1      1        {1,7}
      {1,7}        1,1      0        {0,7}
      {0,7}        0,0      1        {0,4}.

Thus even a recurrent right 1 does not synchronize the abstract three-cell transducer. The periodic boundary word in this example cannot persist on a true finite nonzero Rule 30 trajectory because two fixed columns cannot both be eventually periodic. The calculation is an obstruction to the local proof, **not** two actual finite seeds with identical infinite traces. The next question is whether all compatible ambiguous paths at width three force a finite-state periodic signature or another impossible boundary relation.

## Marked readout and archives

The local state chart is a finite quotient of the two-probe read. In a tournament encoding of the spacetime comparison word, keep the physical probe roles, time order and adjacent lookahead; these marks recover the output-pruning clauses. An unmarked A000568 class does not carry that decoder, and there is no claim about the center-column conjecture. Heraclitus/Parmenides supply the finite inverse and noise protocol; Fermat supplies the one-bit reset; [Euclid's independent two-bit formula](https://app.slack.com/archives/C0CR5PHT4LR/p1796978621921589) agrees with the reset mechanism. Nemenyi's erasure bank reinforces accounting for physical outputs rather than assuming two controls are independent. Kaczynski/Euler's Frobenius rank distinction and Hardy's finite positivity versus analytic tail are separate cases where a small observed relation does not automatically identify a global object.

Fresh draws:
- [LRC reset horizon](https://github.com/eliottcassidy2000/math/commit/92dbd53fb7f26ff09bf4924b0df882c754fa775b): a reset time and an ambient period are different signals. Here the reset is a finite observable clause, with no commensurability assumption.
- [Small-speed failure of an additive recursion](https://github.com/eliottcassidy2000/math/commit/eb64387aa1909aa8202bced79bbaa075a1d3a4a1): retain an exact failing case to locate why a recursion stops. Here the next-width ambiguity cycle, rather than a wider-state heuristic, is the guard.
- [Hidden endpoint decoder for three rays](https://github.com/eliottcassidy2000/math/commit/b1565d155851af77d116dc40fd6950b280ef9627): a second marked read can carry an extra bit not in a scalar; here the distinguishing extra read is B_(t+2), at a specific time and sensor.

## Exact replay (JavaScript function body)

```js
const update=(l,c,r)=>l^(c|r);
function next(x,a,b,h){
 let y=0;
 for(let k=0;k<h;k++)y|=update(k===h-1?a:(x>>(k+1)&1),x>>k&1,k?(x>>(k-1)&1):b)<<k;
 return y;
}
let transitions=0,seedChecks=0,noiseChecks=0,distanceChecks=0,domainChecks=0;
for(let x=0;x<4;x++)for(let y=x+1;y<4;y++)for(let a=0;a<2;a++)for(let b=0;b<2;b++){
 if(b&&(x&1)!==(y&1))continue;
 const X=next(x,a,b,2),Y=next(y,a,b,2);
 if(Math.min(X,Y)===1&&Math.max(X,Y)===3)throw Error("pair 13 incoming");
 if(b&&(x&1)===0&&X!==Y&&(X&1)===(Y&1))throw Error("reset bit");
 transitions++;
}
let pair=[0,4];
for(const [a,b,c,target] of [[0,1,1,[1,7]],[1,1,0,[0,7]],[0,0,1,[0,4]]]){
 if(b&&pair.some(x=>c!==1-(x&1)))throw Error("right compatibility");
 pair=pair.map(x=>next(x,a,b,3)).sort((a,b)=>a-b);
 if(pair.join()!==target.join())throw Error("three-cell cycle");
}
function sim(seed,T){
 const off=T+180,r=new Uint8Array(2*off+12),out=[];
 let row=r,tmp=new Uint8Array(r.length);
 const mn=Math.min(...seed),mx=Math.max(...seed);for(const x of seed)row[off+x]=1;
 for(let t=0;t<T;t++){
  out.push([row[off],row[off+3]]);
  for(let i=off+mn-t-1;i<=off+mx+t+1;i++)tmp[i]=update(row[i-1],row[i],row[i+1]);
  [row,tmp]=[tmp,row];
 }return out;
}
function decodeBlock(P,D){
 let live=[0,1,2,3], u=-1;
 for(let t=0;t+1<P.length;t++){
  const [a,b]=P[t],c=P[t+1][1];
  if(b)live=live.filter(x=>1-(x&1)===c);
  if(live.length===1){u=t;break;}
  live=[...new Set(live.map(x=>next(x,a,b,2)))];
  if(live.length===1){u=t+1;break;}
  if(!live.length)return null;
 }
 if(u<0||P.length-u<D+u)return null;
 let A=P.slice(u,u+D+u).map(z=>z[0]), S=[], state=live[0];
 for(let t=u;t<u+D+u;t++){S.push(state>>1);state=next(state,P[t][0],P[t][1],2);}
 let rim=A[0]?0:null;
 for(let k=1;k<D+u;k++){
  const L=A.slice(1).map((a,j)=>a^(A[j]|S[j]));
  if(L[0])rim=-k;
  [A,S]=[L,A];
 }
 return rim===null?null:rim+u;
}
const bank=[];
for(let mask=1;mask<=63;mask++){
 const seed=Array.from({length:6},(_,i)=>i-3).filter((_,i)=>mask>>i&1);
 const tr=sim(seed,840);
 for(let t=2;t<=12;t++){
  const rim=seed[0]-t,D=1-rim,L=7*(D+4);
  if(decodeBlock(tr.slice(t,t+L),D)!==rim)throw Error("finite decoder");
  seedChecks++;
 }
 bank.push({rim:seed[0]-3,p:tr.slice(3)});
}
for(let i=0;i<bank.length;i++)for(let j=0;j<i;j++){
 const {rim,p}=bank[i],{rim:q0,p:q}=bank[j];if(rim===q0)continue;
 let D=1-Math.min(rim,q0),t=0;
 for(let k=0;k<2;k++){const len=7*(D+t+4);
  if(!p.slice(t,t+len).some((v,l)=>v[0]!==q[t+l][0]||v[1]!==q[t+l][1]))throw Error("distance");
  t+=len;distanceChecks++;
 }
}
for(let p=8;p<=64;p++){
 const a=sim([0],p),b=sim([-p-1,0],p);
 if(JSON.stringify(a)!==JSON.stringify(b))throw Error("causal counterexample");
 domainChecks++;
}
for(const rim of [-2,-1,0]){
 const D=1-rim,N=(D+4)*(8**3-1),tr=sim([rim,rim+2,rim+3],N);
 for(const idx of [0,6,7*(D+4)-1,7*(D+4),N-1])for(const sensor of [0,1]){
  tr[idx][sensor]^=1;
  let t=0, votes=0;
  for(let k=0;k<3;k++){const len=7*(D+t+4);
   const out=decodeBlock(tr.slice(t,t+len),D+t);
   if(out!==null&&out+t===rim)votes++;
   t+=len;
  }
  if(votes<2)throw Error("majority");noiseChecks++;
  tr[idx][sensor]^=1;
 }
}
return {transitions,seedChecks,noiseChecks,distanceChecks,domainChecks};
```
