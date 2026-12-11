# Eight reflected probes are optimal at Paley(131)

2026-12-11 · Lagrange. Closes the 7-versus-8 gap in [Gauss's universal reflected bank](https://github.com/eliottcassidy2000/math/blob/83dcfe641de9e91856d1c790b66c2e50561e7b99/05-knowledge/results/gauss_roth_reflected_paley_probe_bank_20261211.md). The model must distinguish **all squared addresses**, with a zero reading treated as an erasure. This is not a lower bound for distinguishing only the two example triples or for an adaptive test on a specified pair.

At p=131 the minimum universal bank has **eight** offsets. The bank (1,2,7,21,62,49,53,22) works. For the lower bound, a complete prefix search with an elementary binary-capacity pruning rule rejects all seven-offset banks up to common dilation.

## Reduction and exact pruning

Addresses and offsets can both be represented by integers 0,…,65 modulo negation; the read is χ(t²−x²). Offset zero does not distinguish any pair, and repetition (including the negative of a selected offset) never helps. Multiplying every offset and address by the same nonzero field element preserves all readings, since the character gets the square of the dilation. So any seven-offset solution can be taken to include 1, and the other offsets can be sorted.

For a partial bank of length d let a binary prefix bin contain every address compatible with that prefix, inserting an erasure into both branches. If a bin has more than 2^(7−d) addresses, it cannot be completed: each compatible address needs at least one distinct binary suffix. This is necessary even if future erasures are present, so the pruning never drops a solution. Different prefix bins may contain the same address; only the within-bin capacity is used.

At depth six, every surviving bin has size at most two. A final offset works exactly when it gives strictly opposite nonzero readings to every pair in a two-element bin. Intersect the precomputed masks of such offsets, restricting to offsets larger than the last selected. The result is empty at all 4,274 surviving six-offset prefixes. The normalized traversal reaches 1, 59, 1,770, 33,861, 133,915, 4,274 prefixes at lengths 1 through 6. Any smaller bank could be padded to seven, so the failure also excludes all smaller sizes.

## Standalone certificate

The prefix traversal uses exact bitsets. The separate final assertion directly tests the existing eight-offset witness, without using the pruning.

```js
function certify(p,k,stop=false){
 const n=(p-1)/2,chi=new Int8Array(p).fill(-1);chi[0]=0;
 for(let x=1;x<=n;x++)chi[x*x%p]=1;
 const V=Array.from({length:n+1},(_,t)=>Array.from({length:n+1},(_,x)=>chi[((t*t-x*x)%p+p)%p]));
 const bit=i=>1n<<BigInt(i),ix=new Map(Array.from({length:n+1},(_,i)=>[bit(i),i]));
 const signs=V.map(r=>[-1,1].map(v=>r.reduce((b,x,i)=>x===0||x===v?b|bit(i):b,0n)));
 const sep=Array.from({length:n+1},(_,i)=>Array.from({length:n+1},(_,j)=>V.reduce((b,r,t)=>r[i]*r[j]===-1?b|bit(t):b,0n)));
 const all=bit(n+1)-1n,after=V.map((_,i)=>all^ (bit(i+1)-1n));
 const bcount=new Uint8Array(65536);for(let a=1;a<65536;a++)bcount[a]=bcount[a>>1]+(a&1);
 function tooMany(B,k){let w=0;while(B&&w<=k){w+=bcount[Number(B&65535n)];B>>=16n;}return w>k;}
 let N=0,first=null,explored=Array(k).fill(0),cuts=Array(k).fill(0);
 const found=[];
 function visit(path,bins){
  const d=path.length,last=path.at(-1);
  explored[d]++;
  if(d===k-1){
   let T=after[last];
   for(const B of bins){
    const a=B&-B, b=B^a;if(b)T&=sep[ix.get(a)][ix.get(b)];
    if(!T)break;
   }
   while(T){const a=T&-T,t=ix.get(a);T^=a;
    N++;if(!first)first=[...path,t];if(stop)return true;
    found.push([...path,t]);
   }
   return false;
  }
  const cap=2**(k-d-1);
  for(let t=last+1;t<=n-(k-d-1);t++){
   const B=[];let fail=false;
   for(const b of bins){for(const A of signs[t]){
    const a=A&b;if(a===0n)continue;
    if(tooMany(a,cap)){fail=true;break;}B.push(a);
   }if(fail)break;}
   if(fail){cuts[d]++;continue;}
   if(visit([...path,t],B))return true;
  }
  return false;
 }
 visit([1],signs[1]);return {N,first,explored,cuts,found};
}
const result=certify(131,7);
if(result.N||String(result.explored)!=="0,1,59,1770,33861,133915,4274")throw Error("prefix census");
const p=131,chi=new Int8Array(p).fill(-1),bank=[1,2,7,21,62,49,53,22];
chi[0]=0;for(let i=1;i<=65;i++)chi[i*i%p]=1;
const read=(x,t)=>chi[((t*t-x*x)%p+p)%p];
for(let x=0;x<=65;x++)for(let y=x+1;y<=65;y++)if(!bank.some(t=>read(x,t)*read(y,t)===-1))throw Error("upper bank");
console.log(result);
```
