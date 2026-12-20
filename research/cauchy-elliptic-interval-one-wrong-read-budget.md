# A single wrong answer raises the elliptic interval budget from 7 to 12

[Parmenides's noiseless query bound](https://github.com/eliottcassidy2000/abstract-structures/blob/14f9892b412dea40594d0e498ac175c1a1974507/concepts/exact-vs-noisy-traces/elliptic-tournament-interval-arc-query-budget.md) distinguishes the labeled intervals of lengths 9, 10, and 11 on the 20-cycle using 20 fixed reads or 7 adaptive reads. Suppose an adversary may invert **one answer in total** and named coordinates may be reread. The sharp budgets are now **60 fixed reads and 12 adaptive reads**. With rereads forbidden, a one-error guarantee is impossible even adaptively.

By the signed coordinate isometry proved by [Gauss](https://github.com/eliottcassidy2000/math/blob/a5a2b06929842cd2419a0441f57652275693e372/research/gauss-elliptic-level11-interval-corner-isometry.md) and independently by [Neményi](https://github.com/eliottcassidy2000/math/blob/35f4f453f140dbf3acbdc52b5b79627e045bfaf2/research/nemenyi-elliptic-level11-two-optimum-sectors-signed-isometry.md), the same bounds hold for the 60-word corner, and each full strategy transports, even with a wrong answer. This is for a 60-word sector, not a bound for the product with extra independent signs.

## Fixed budget and adaptive certificate

For each named bit there are two allowed intervals differing only on that bit (extend a length-nine interval at that site). A fixed scheme needs three copies of that bit, else the two one-error transcript balls meet. Three copies of all twenty bits suffice by majority. With no rereads, an adversary can force identical transcripts under a pair differing at one site.

Under feedback, a state is a disjoint pair of subsets A,B of the words: candidates with no lie used, or exactly one already used. Reading a coordinate splits each list; one response keeps matching A in A, and moves mismatching A together with matching B to B. A state with at most one candidate is done. With d reads left, (d+1)|A|+|B|≤2^d is necessary: each unused lie gives d possibilities for where to flip plus the truth, and a spent lie gives one transcript. These transcripts are distinct for a fixed candidate even with adaptive queries, and must also be disjoint between candidates in any winning strategy. Early stopping can be extended by padding. The recursion tries all named coordinates whenever this bound does not already reject a state. Rotation permits fixing the very first query to coordinate zero; no later query is fixed, and rereads remain available.

The exact certificate fails at depths 10 and 11 and succeeds at 12. The counting inequality alone rules out depths ≤9 but does not prove 12. The state recursion, not an information estimate, provides both directions.

```js
const W = [];
for (let s=0;s<20;s++) for (const l of [9,10,11]) {
  let x=0; for(let j=0;j<l;j++) x|=1<<((s+j)%20); W.push(x);
}
const full=(1n<<60n)-1n;
const S=Array.from({length:20},(_,i)=>W.reduce((m,w,k)=>
  m|((w>>i)&1?1n<<BigInt(k):0n),0n));
function pc(x){let n=0;while(x){x&=x-1n;n++;}return n;}
const memo=new Map();
function wins(a,b,d,root=false){
  const n=pc(a),j=pc(b);
  if(n+j<=1)return true;
  if(!d||n*(d+1)+j>2**d)return false;
  const key=a|(b<<60n)|(BigInt(d)<<120n);
  if(memo.has(key))return memo.get(key);
  const qs=[];
  for(let i=0;i<(root?1:20);i++){
    const a1=a&S[i],a0=a^a1,b1=(b&S[i])|a0,b0=(b&~S[i])|a1;
    const z0=d*pc(a0)+pc(b0),z1=d*pc(a1)+pc(b1);
    if(Math.max(z0,z1)<=2**(d-1))
      qs.push([Math.max(z0,z1),z0>=z1,a0,b0,a1,b1]);
  }
  qs.sort((x,y)=>x[0]-y[0]);
  for(const [,sw,a0,b0,a1,b1] of qs){
    if(sw ? wins(a0,b0,d-1)&&wins(a1,b1,d-1)
          : wins(a1,b1,d-1)&&wins(a0,b0,d-1)){
      memo.set(key,true);return true;
    }
  }
  memo.set(key,false);return false;
}
const v=[10,11,12].map(d=>wins(full,0n,d,true));
if(v.join()!=="false,false,true") throw Error(v);
```

The [exact versus noisy traces atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) supplies the right separation: once a lie is spent, a continuation from that candidate is not interchangeable with a still-clean one. All results here concern the finite labeled sectors, not the elliptic rank.
