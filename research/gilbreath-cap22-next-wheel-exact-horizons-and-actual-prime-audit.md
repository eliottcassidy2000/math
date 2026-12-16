# Cap-22 collars on the 17 and 19 wheels, and on actual primes

The [13-wheel tradeoff](https://github.com/eliottcassidy2000/math/blob/fa82cdd4534b4ec671760a17677e5b7dc0c5b697/research/gilbreath-thirteen-wheel-sharp-22-30-78-and-2048-wall.md) leaves two minimizing alphabets that can continue indefinitely with marked first gaps 4,6. As in the [earlier cap-14 audit](https://github.com/eliottcassidy2000/math/blob/b6a9d9d827a3495865da35e34a2278caf96055ce/research/gilbreath-14-gap-wheel-next-primes-and-256-cycle-admissibility-cutoff.md), test their entire languages separately from the particular permanent-reset witness.

All counts below start **after** the initial gap 4, and include the prescribed 6.
```
Alphabet                      wheel through 17   through 19    actual primes through 10^8
6,12,14,18,22                        3516           1659              11 (three starts)
6,12,18,20,22                        7277           1873              10 (two starts)
all even gaps at most 22             14249           8730             202 (one start)
```
Each wheel entry is the exact finite maximum, including legal wheel start choice. In particular the through-19 wheel entries are unconditional upper bounds on these named collars in consecutive primes starting above 19. They need not be attained there. The two minimizing sparse alphabets reverse their ranking in the finite prime scan: the second lasts longer on both wheels, while the first lasts longer in the primes through 10^8.

The actual eleven-gap sparse records start at 8,640,703; 24,638,347; and 37,720,027. The ten-gap records start at 10,253,263 and 15,998,443. The unrestricted cap-22 record starts at 43 (the first two gaps are 43→47→53) and ends at 1327.

## The 2048 witness is globally admissible only through 37 gaps

Here count the initial 4 as well. The explicit witness in the 13-wheel note first fills a residue set **at gap 38, mod 17**. Its first 37 gaps are admissible at every prime: at most 38 residues are occupied, so primes larger than 38 cannot be filled. The gap that breaks admissibility adds the sole missing class. Hence no translate of its first 38 gaps with all endpoint primes above 17 can occur, even without requiring consecutiveness. Its first three marked reheats can occur before this obstruction enters, but that fact does not supply an actual occurrence.

The exact initial gap list including the forbidden extension is:
```
4,6,12,6,6,6,12,12,6,12,6,6,14,12,12,6,6,18,12,6,12,12,6,12,22,6,12,12,14,6,18,6,12,12,6,6,6,12
```
The strip's wheel return and the [actual-prime ambiguity of companion drivers](https://github.com/eliottcassidy2000/math/blob/e3e484e3954d5194261604d2853b4167f985d13a/research/gilbreath-six-twelve-prime-collars-billion-and-trace-alias.md) are separate information. Likewise the [composite-hole budget](https://github.com/eliottcassidy2000/math/blob/6128b7123ff65873521b53b59d9d14204bf62e96/research/gilbreath-six-twelve-collar-composite-hole-wheel-budget.md) shows why even fully admissible endpoints do not enforce consecutiveness. The [prime-ending circulation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md) contributed the move of opening the finite phase at a cut that no valid edge crosses.

## Replay

The normalized barriers are [19051,19064] for the through-17 wheel and [2394884,2394901] for the through-19 wheel. Each brackets more forbidden positions than one permitted edge can cross. Unwrap at the right endpoint. In the topological sweep start a path with length one at every site whose two marked predecessors (for previous gaps 6 and 4) are legal. Extend every allowable prior path by one. No circular history is lost across the forbidden cut.

```js
const lists=[[3,6,7,9,11],[3,6,9,10,11],Array.from({length:11},(_,i)=>i+1)];
function wheel(P,left,right){
 const M=P.reduce((a,b)=>a*b,1),ok=new Uint8Array(M).fill(1);
 for(const p of P)for(let i=0;i<M;i+=p)ok[i]=0;
 if(!ok[left]||!ok[right]||right-left<=11||
    ok.slice(left+1,right).some(Boolean))throw Error("cut");
 return lists.map(A=>{
  const D=new Int32Array(M);let max=0;
  for(let z=0;z<M;z++){
   const x=(z+right)%M;if(!ok[x])continue;
   if(ok[(x+M-3)%M]&&ok[(x+M-5)%M])D[z]=1;
   for(const a of A)if(z>=a&&D[z-a])D[z]=Math.max(D[z],D[z-a]+1);
   max=Math.max(max,D[z]);
  }
  return max;
 });
}
const P=[3,5,7,11,13,17,19];
if(wheel(P.slice(0,6),19051,19064).join()!=="3516,7277,14249"||
   wheel(P,2394884,2394901).join()!=="1659,1873,8730")throw Error("wheel");
function actual(B){
 const C=new Uint8Array((B+1)>>1),N=C.length;
 for(let i=1;(2*i+1)**2<=B;i++)if(!C[i]){
  const p=2*i+1;for(let j=(p*p-1)>>1;j<N;j+=p)C[j]=1;
 }
 const A=lists.map(L=>L.map(a=>2*a)),rec=A.map(()=>({len:0,start:0,max:0,starts:[]}));
 let pen=2,prev=3,gPrev=1;
 for(let j=2;j<N;j++)if(!C[j]){
  const p=2*j+1,g=p-prev;
  for(let k=0;k<A.length;k++){
   const r=rec[k];
   if(r.len&&!A[k].includes(g))r.len=0;
   if(r.len)r.len++;
   else if(g===6&&gPrev===4&&pen>19){r.len=1;r.start=pen;}
   if(r.len&&r.len>=r.max){
    if(r.len>r.max){r.max=r.len;r.starts=[];}r.starts.push(r.start);
   }
  }
  pen=prev;prev=p;gPrev=g;
 }
 return rec.map(r=>[r.max,r.starts]);
}
if(JSON.stringify(actual(100000000))!==
 "[[11,[8640703,24638347,37720027]],[10,[10253263,15998443]],[202,[43]]]")throw Error("sieve");
const W=[4,6,12,6,6,6,12,12,6,12,6,6,14,12,12,6,6,18,12,6,12,12,6,12,22,6,12,12,14,6,18,6,12,12,6,6,6,12],S=[0];for(const a of W)S.push(S.at(-1)+a);
const bad=[];
for(let p=2;p<=S.length;p++){
 if(Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).some(q=>p%q===0))continue;
 if(new Set(S.slice(0,-1).map(x=>x%p)).size===p)throw Error("admissible prefix");
 if(new Set(S.map(x=>x%p)).size===p)bad.push(p);
}
if(bad.join()!=="17")throw Error("first veto");
```
None of these checks bounds the arbitrary prime gap or determines the leading wall of Gilbreath.
