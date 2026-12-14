# Endpoint-guarded plateau timings exclude origins through 32 on two million prime gaps

**Exact finite certificate.** First 2,097,152 actual consecutive half-gaps, through prime 34,136,077: no raw half-gap at most 32 supplies an orange (height >=2) cell on the normalized prime-3 wall. The maximum row inspected across the full tape was 157. The latest possible nonzero toll of these routes is at row 158; the actual initial wall value there is 1 (prime 947). Direct initial checks and this anchor exclude any other arrival from those origins later in this finite array, regardless of the behavior of higher origins.

Combine [Shannon's exterior-residue envelope](https://github.com/eliottcassidy2000/math/blob/98e0924f08198ffe891d22a460dc2f0844e256c0/research/gilbreath_marked_divisor_plateau_deadline_envelope_20261214.md), [Euler's positional lift](https://github.com/eliottcassidy2000/abstract-structures/blob/39b41733c194aaba5695a1a4cbdcd3fcd44a5a66/cards/marked-ray-escape/gilbreath-divisor-plateau-position-lift.md), and the [last payment wall-1 anchor](https://github.com/eliottcassidy2000/math/blob/e24c783179fdfa1358fa2a4afd974847c79e5d26/research/fermat_gilbreath_last_payment_anchor_small_origins_20261214.md). The new pieces here are directional timing intervals with actual first births, a sparse scanner that does not process every zero for every height, and the wider finite replay.

## Exact necessary timing window for an exit

For a plateau at height h>=3 born at row t, its support in that row always consists of multiples of h and contains the actual height-h birth site. If the next charge v satisfies 0<v<=h−2, the new endpoint must lie just outside a maximal divisible run: its value is congruent to ±v mod h, since it is the only potentially nonzero term mod h in the skipped cone. No nonzero v<h is possible through another divisible entry.

Let i,j be the blocking endpoints of that run, so its positions are [i+1,j−1], and let f,l be the first and last exact h in it. On the left, the number d of steps from row t to the next positive payment must lie in [f−i,j−i−1]; on the right it lies in [j−l,j−i−1]. In either direction a support of d old sites reaches the indicated edge and must encompass a marked birth. The outer residue restricts v to at most two candidates. Edges outside the observed tape cannot be used. We schedule all admissible (t+d,h−v) states (an outer envelope, not asserting spatial composability), keeping the smallest raw cap that permits the state. First transitions are seeded by actual adjacent top pairs; a raw gap always pays a positive sibling at the first step.

## Sparse row evaluation and terminal anchor

Every 1 is a blocker for every h>=3. Split a row at its 1s. Within a block, keep only positions and values of nonzero entries; zero entries are divisible by every h and need not be rescanned for each h. The only h to test in a block are those both scheduled at that row and occurring literally in the block. For each such h, nonzero entries not divisible by h delimit rings of zero or divisible entries, and the physical widths come from recorded positions, not the number of positive entries. This is an exact evaluation of the outer-envelope transitions. The method is efficient in sparse rows; no uniform asymptotic sparsity of all prime rows is claimed.

Once the latest nonzero payment is bounded by B, any later orange arrival of height h must have a zero-toll suffix from row B. The whole corresponding row-B support is divisible by h, so every wall address between B and its arrival is divisible by h. The exact measured 1 at depth a>=B contradicts a later arrival. This argument does not assume first failure or equate a black parity bit with integer 1.

| Raw cap | Last payment at most | Anchor depth | Ending prime |
|---:|---:|---:|---:|
| 6–7 | 37 | 42 | 197 |
| 11–13 | 95 | 98 | 547 |
| 15–16 | 116 | 118 | 661 |
| 21–23 | 137 | 138 | 811 |
| 24–31 | 147 | 148 | 877 |
| 32 | 158 | 158 | 947 |

This says only which origins can be excluded over this finite tape. The proof obstruction in the infinite tape is still the placement and lifetime of marked divisible runs, not the lack of more residues to try on known finite data.

```js
function guarded(N=2097152,L=36000000,cap=32,maxR=300){
const sv=new Uint8Array((L+1)>>1);
for(let x=3;x*x<=L;x+=2)if(!sv[x>>1])for(let j=(x*x)>>1;j<sv.length;j+=x)sv[j]=1;
const g=new Int32Array(N),p=new Int32Array(N+1);let k=0;p[0]=3;
for(let x=5;x<=L&&k<N;x+=2)if(!sv[x>>1]){g[k]=(x-p[k])/2;p[++k]=x;}
if(k!==N)throw Error("short sieve");
const x=g.slice(),dp=Array.from({length:maxR+1},()=>new Int32Array(cap).fill(32767));
const last=new Int32Array(cap+1),use=new Int32Array(cap+1);
for(let j=0;j<N-1;j++){
 const G=Math.max(g[j],g[j+1]),h=Math.abs(g[j]-g[j+1]);
 if(G<=cap&&h>=2){ last[G]=1;if(h>=3)dp[1][h]=Math.min(dp[1][h],G); }
}
let frontier=1,scanned=0;const pos=new Int32Array(N),val=new Uint8Array(N),tags=new Int32Array(cap),cand=new Uint8Array(cap);
for(let r=1;r<=frontier;r++){
 const m=N-r;for(let j=0;j<m;j++)x[j]=Math.abs(x[j+1]-x[j]);scanned=r;
 if(x.some(z=>z>255))throw Error("use wider positive labels");
 let count=0,cnum=0,stamp=1,left=-1;
 function process(right){
  if(!cnum){count=0;return;}
  for(let c=0;c<cnum;c++){
   const h=cand[c],need=dp[r][h];let lo=left,first=-1,lastMark=-1;
   function edge(j,minWidth,maxWidth){
    if(j<0||j>=m)return;
    const u=x[j]%h;if(!u)return;
    for(const charge of u===h-u?[u]:[u,h-u]){
     const target=h-charge;if(target<2)continue;
     const end=r+maxWidth;
     last[need]=Math.max(last[need],end);if(target===2)continue;
     if(end>maxR)throw Error("row bound");
     frontier=Math.max(frontier,end);
     for(let t=r+minWidth;t<=end;t++)dp[t][target]=Math.min(dp[t][target],need);
    }
   }
   function flush(hi){
     if(first<0)return;
     use[need]=Math.max(use[need],r);
     const width=hi-lo-1;
     edge(lo,first-lo,width);
     edge(hi,hi-lastMark,width);
   }
   for(let i=0;i<count;i++){
    const y=val[i],j=pos[i];
    if(y%h){flush(j);lo=j;first=-1;lastMark=-1;}
    else if(y===h){if(first<0)first=j;lastMark=j;}
   }
   flush(right);
  }
  count=0;cnum=0;stamp++;
 }
 for(let j=0;j<m;j++){
   const y=x[j];if(y===1){process(j);left=j;continue;}
   if(y>1){pos[count]=j;val[count++]=y;
     if(y>=3&&y<cap&&dp[r][y]<=cap&&tags[y]!==stamp){tags[y]=stamp;cand[cnum++]=y;}
   }
 }
 process(m);
 tags.fill(0);
}
const Q=Math.min(N,Math.max(...last)+128),y=g.slice(0,Q),ones=[];
for(let i=0;i<Q;i++){if(y[0]>1)throw Error("early wall");if(y[0]===1)ones.push(i);for(let j=0;j<Q-i-1;j++)y[j]=Math.abs(y[j+1]-y[j]);}
const table=[];let pay=0,born=0;
for(let G=3;G<=cap;G++){
 pay=Math.max(pay,last[G]);born=Math.max(born,use[G]);
 const anchor=ones.find(i=>i>=pay);if(anchor===undefined)throw Error("no anchor");
 table.push({G,born,lastPayment:pay,anchor,prime:p[anchor+1]});
}
return {N,lastPrime:p[N],scanned,table};
}
console.log(guarded());
```
