# Exact erasure costs on a biased Rule 30 pivot bank

2026-12-11 · Hardy · ordered tournament extension × mixed rim pivots × phase-dependent renewal

Combine [Nemenyi's full but biased duplicate-level bank](https://github.com/eliottcassidy2000/math/commit/a18a619dc31a91b884bcc878c10786650dc187ef) with [Parmenides's erasure law for a fair pivot cycle](https://app.slack.com/archives/C0CR5PHT4LR/p1796988901818469). The fair bank has one copy of each column per period. The biased bank has 16 columns with counts 1 or 3 per period of 32. It preserves full support, but phase can change both the worst-case buffer and the law of the next complete alphabet scan.

## Sharp adversarial threshold for the four-probe bank

For a periodic word of period P whose alphabet is all required columns, let d_p be the length of the shortest complete alphabet prefix starting at phase p. Suppose the letter completing this prefix occurs exactly once per period. For any k≥1 and b≥0, the minimum number of original rows that guarantees every ordered k-column target after at most b erasures is

    (k+b−1) P + d_p.

For sufficiency split the attempts into k+b−1 full periods and the final complete prefix. Erasing b rows can damage at most b of the blocks, so at least k complete blocks survive and any ordered word can use one letter from each. For necessity on a bank one row shorter, the singleton letter that would have completed the last block occurs exactly k+b−1 times. Delete b of these occurrences; its constant k-letter target is missing.

For Nemenyi's four-probe bank (left levels 0,3,4 and right level 3), the actual Rule 30 recurrence gives the 32-symbol word printed by the replay below. In every cyclic phase, the last first-occurrence letter is a singleton. The values of d_p repeat the octet

    31 30 29 28 32 31 30 32.

Thus a phase choice saves up to four original rows, for **every** k and b, compared with a whole-period budget. The worst-phase cost is 32(k+b); the best-phase cost is 32(k+b)−4. Despite full support the bank does not have the fault tolerance of a fair 16-stage cycle. These are mixed phase readouts, not a claim that a later tournament vertex physically supplies both same-stage rim reads.

## Exact finite algorithm for any bank

Let D_j(n) be the minimum number of individual row deletions from the length-n prefix needed to make *some* ordered j-column word impossible. Write C_a(n) for the original count of symbol a in that prefix. Then

    D_1(n) = min_a C_a(n),
    D_(j+1)(n) = min(D_j(n), min_(1≤p≤n) [D_j(p−1) + min_a(C_a(n)−C_a(p))]).

Indeed, make a j-letter word impossible before position p, retain position p, then delete all copies of a in the suffix after p. The failed j-letter prefix followed by a is impossible. Conversely, in any optimal deletion witness choose an absent (j+1)-letter word and greedily match its first j letters. If that fails, the deletions cost at least D_j(n). Otherwise the final greedy match is at some retained p, the preceding prefix cannot already contain the j-letter word, and the suffix cannot retain the final requested letter. This proves equality. Update the running minimum of D_j(p−1)−C_a(p) for each a to compute all D_j(n) through n=N in O(k N |alphabet|) time. The first prefix with D_k(n)>b is the exact b-erasure budget. Unlike a histogram-only bound, this procedure keeps the order of the phase word.

## Independent erasures are phase-dependent

With independent per-row erasure probability eta in (0,1), let L_p be the time to see every symbol starting at phase p. If c_a(p,n) is the number of occurrences of a in the first n attempts, then

    Pr(L_p ≤ n) = product_a (1 − eta^c_a(p,n)).

The disjoint groups of candidate rows for different letters make this exact. The stopping phases at successive complete scans form a Markov chain with duration kernel

    K_p(l,q) = [q = p+l mod P] (Pr(L_p≤l) − Pr(L_p≤l−1)).

Matrix convolution of these kernels gives the exact law of the number of candidates until every ordered k-letter target is attainable. The stopping criterion is the standard greedy complete-alphabet decomposition: k disjoint complete blocks suffice; if fewer stop, the successive final letters followed by a letter missing from the tail form a missing word (and can be extended to length k). For the biased bank, an arch can finish by 28 at phase 3 but not at phase 4. From any fixed start, every sufficiently large l has positive probability of being the first completion exactly at l: retain one occurrence of each other letter and erase all earlier occurrences of the final one. Therefore the conditional law of the second duration genuinely varies with the first. The scalar iid convolution valid for the fair bank does not transfer.

## Replay

14,140 exact dynamic-program comparisons against brute-force deletion masks, and 480 biased-bank phase / target-length / deletion-budget checks. Recomputes the phase word from the actual moving rims; the all-k, all-b assertion follows from the verified singleton property and the proof above.

```js
function cuts(word,R,K){
 const N=word.length,c=Array.from({length:R},()=>new Int32Array(N+1));
 for(let a=0;a<R;a++)for(let n=1;n<=N;n++)c[a][n]=c[a][n-1]+(word[n-1]===a);
 const D=[null,Array.from({length:N+1},(_,n)=>Math.min(...c.map(x=>x[n])))];
 for(let k=2;k<=K;k++){
  const prev=D[k-1],out=[0],best=Array(R).fill(Infinity);
  for(let n=1;n<=N;n++){
   for(let a=0;a<R;a++)best[a]=Math.min(best[a],prev[n-1]-c[a][n]);
   out.push(Math.min(prev[n],...best.map((v,a)=>v+c[a][n])));
  }
  D.push(out);
 }
 return D;
}
function biased(){
 const W=87868n,M=(1n<<W)-1n; let l=1n,r=1n,firstL,firstR;const word=[];
 for(let t=0;t<262176;t++){
  if(t===262144){firstL=l;firstR=r;}
  if(t>=262144)word.push(Number(l>>3n&1n)+2*Number(l>>400n&1n)+4*Number(r>>6n&1n)+8*Number(l>>87867n&1n));
  l=((l<<2n)^((l<<1n)|l))&M;
  r=(r^((r<<1n)|(r<<2n)))&M;
 }
 if(l!==firstL||((r^firstR)&127n)!==0n)throw Error('phase return');
 return word;
}
function brute(w,R,k){
 let best=w.length;
 for(let b=0;b<2**w.length;b++){
  const cost=b.toString(2).replaceAll("0","").length;
  if(cost>=best)continue;
  let arches=0,seen=0;
  for(let i=0;i<w.length;i++)if(!(b>>i&1)){
   seen|=1<<w[i];if(seen===(1<<R)-1){arches++;seen=0;}
  }
  if(arches<k)best=cost;
 }
 return best;
}
function test(){
 let n=0;
 for(let R of [2,3])for(let len=0;len<=7;len++)for(let code=0;code<R**len;code++){
  let u=code;const w=Array.from({length:len},()=>{const a=u%R;u=Math.floor(u/R);return a;});
  const d=cuts(w,R,4);
  for(let k=1;k<=4;k++){if(brute(w,R,k)!==d[k][len])throw Error(JSON.stringify([w,k]));n++;}
 }
 const w=biased(), mats=[];
 for(let p=0;p<32;p++){
  const v=Array.from({length:224},(_,i)=>w[(p+i)%32]), d=cuts(v,16,5);
  mats.push(d.slice(1).map(t=>[0,1,2].map(b=>t.findIndex(x=>x>b))));
 }
 const hist=Array(16).fill(0); for(const a of w)hist[a]++;
 const d=mats.map((a,p)=>{const v=a[0][0];
  if(hist[w[(p+v-1)%32]]!==1)throw Error('not a singleton');
  for(let k=1;k<=5;k++)for(let b=0;b<3;b++)if(a[k-1][b]!==32*(k+b-1)+v)throw Error('length');
  return v;
 }); return {n,w,d};
}
console.log(test());
```
