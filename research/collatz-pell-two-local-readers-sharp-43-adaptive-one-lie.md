# Local feedback achieves 43 bits with one wrong bit

For the exact Cartesian Pell board with alphabet sizes M=3,281,302 and N=37,643, the adaptive local cost with one lie is **43 bits**. It matches the pooled optimum and closes the [43–44 gap](https://github.com/eliottcassidy2000/math/blob/d2f1f1b67e0b3097848721d4a64ff40d242a2be7/research/collatz-pell-two-prime-one-wrong-bit-local-vs-pooled.md). Every question is a binary predicate of one address, selected by the decoder from the previous replies.

## The first 23 questions

Assign large-address labels to distinct 22-bit words. Compute a four-bit syndrome using all fifteen nonzero four-bit columns among its 22 columns (the remaining seven can repeat column 1). Exclude syndromes 0, 1 and 2. The remaining 13·2^18 words suffice. Each assigned word has at least three unassigned one-bit neighbors, one obtained by toggling the named column that changes its syndrome to each of the three excluded ones.

Read the 22-bit word.
- If the transcript is not assigned, the lie has been spent: there are at most 22 possible large addresses and all 37,643 small addresses. Clean local identification costs at most 5+16 further bits.
- If assigned, call its large address distinguished. There are at most b=19 spent-lie large rivals from neighboring assigned words. Ask whether the large address is the distinguished one or one of k=max(0,b−15) chosen rivals. A no leaves at most b−k+1≤16 possible large addresses and the lie is spent, so 4+16 further bits suffice. A yes leaves a distinguished large address with the lie still available and at most k≤4 spent-lie large rivals.

## The last 20 questions

The yes branch is exactly state (b,c,d)=(k,37643,0). The unspent pairs have the distinguished large address and one of c small addresses; the spent pairs are the b large rivals crossed with those c small addresses, together with the distinguished address crossed with d other small addresses. These sets are disjoint. The live labels, not merely their counts, are maintained by the decoder.

- A small-reader query that includes x of the c and y of the d gives states (b,x,y+c−x) and (b,c−x,d−y+x).
- A large-reader question including the distinguished address and k of the b rivals gives state (k,c,d) on yes. On no the lie is spent and the state is a clean rectangle of size (b−k+1) by c. If c=0, the whole state is the clean small list of size d.

The attached executable construction finds and verifies a 20-query decision DAG for (4,37643,0). Fewer rivals can be padded with dummy labels, so the single certificate handles all yes branches. The weight (r+1+b)c+d is only used to prune proposed subtrees. The separate verifier checks both outcomes of each installed query and every leaf, so no unsearched split is needed to justify success.

Finally an n-bit adaptive protocol must accommodate n+1 distinct padded transcripts per secret pair (no flip and the n choices of a single flip), and transcript sets of different pairs must be disjoint. Since 43MN>2^42, 42 queries cannot work even pooled. Hence 43 is exact.

```js
const memo=new Map(), plan=new Map();
const N=37643,M=3281302;
const lg=x=>x<=1?0:Math.ceil(Math.log2(x));
const key=(...x)=>x.join(",");
function solve(b,c,d,r){
 if(!c)return lg(d)<=r;
 const weight=(r+1+b)*c+d;
 if(weight>2**r)return false;
 if(c===1&&b+d===0)return true;
 if(r===0)return false;
 const j=key(b,c,d,r);
 if(memo.has(j))return memo.get(j);
 function win(q){memo.set(j,true);plan.set(j,q);return true}
 for(let k=0;k<b;k++)
  if(lg(b-k+1)+lg(c)<=r-1&&solve(k,c,d,r-1))return win(["A",k]);
 const C=2**(r-1),u=r+b-1;
 for(let delta=0;delta<=Math.min(c,24);delta++){
  const x=Math.floor(c/2)+(delta%2?Math.ceil(delta/2):-delta/2);
  if(x<0||x>c)continue;
  const low=Math.max(0,weight-C-c-u*x),high=Math.min(d,C-c-u*x);
  if(low>high)continue;
  const ys=high-low<=10?Array.from({length:high-low+1},(_,i)=>low+i)
    :[Math.max(low,Math.min(high,Math.floor(d/2))),low,high];
  for(const y of ys)
   if(solve(b,x,y+c-x,r-1)&&solve(b,c-x,d-y+x,r-1))return win(["B",x,y]);
 }
 memo.set(j,false);return false;
}
const seen=new Set();
function check(b,c,d,r){
 if(r<0)throw Error("depth");
 if(!c){if(lg(d)>r)throw Error("clean small factor");return}
 if(c===1&&b+d===0)return;
 const j=key(b,c,d,r);if(seen.has(j))return;seen.add(j);
 const [q,x,y]=plan.get(j);
 if(q==="A"){
  if(x<0||x>=b||lg(b-x+1)+lg(c)>r-1)throw Error("A labels");
  check(x,c,d,r-1);
 }else{
  if(q!=="B"||x<0||x>c||y<0||y>d)throw Error("B labels");
  check(b,x,y+c-x,r-1);
  check(b,c-x,d-y+x,r-1);
 }
}
if(13*2**18<M||44*M*N>2**43||43*M*N<=2**42)throw Error("sizes");
if(!solve(4,N,0,20))throw Error("missing strategy");
check(4,N,0,20);

```
