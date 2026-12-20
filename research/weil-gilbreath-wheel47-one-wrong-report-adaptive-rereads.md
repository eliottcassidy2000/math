# Adaptive rereads correct one wrong report in ten attempts

On the [54-state 47-wheel integer row-110 model](https://github.com/eliottcassidy2000/math/blob/f8f3c1066bbe2337204cf8c2d4a10cd76f02eba9/research/nemenyi-gilbreath-row110-exact-wheel-query-frontier.md), one silent wrong raw report can be corrected with **exactly ten adaptive raw attempts** if sites may be reread. This compares with [16 fixed raw attempts, or 11 raw sites and one ternary checksum](https://github.com/eliottcassidy2000/math/blob/287213c2bf37cb3b64b585a10338fc2966f3ede3/research/weil-gilbreath-wheel47-one-wrong-report-trit-and-reread-frontier.md). If the desired output is only whether the integer seed equals the actual fixture's seed, the minimax budget over all 54 states is **nine**; its fixed budget is still 16, because the distance-two support graph is unchanged by merging the non-actual outputs.

## The centered case has a short proof

For certification centered on the actual tape, its four disjoint forbidden pairs give a direct sharp adaptive budget of **nine**. On the all-honest transcript at least two reports from each pair are necessary: otherwise the bad tape that changes just that pair can mimic it with one wrong report. If an eight-attempt strategy existed it would thus spend precisely two attempts per pair along that transcript. Flip the last reply. The actual input can generate this transcript by using its lie on the last reply, while the bad tape for that last pair can generate it by using its lie on the only earlier query from the pair. No eight-attempt strategy can distinguish them.

For the upper bound read both endpoints of all four pairs. With no mismatches the actual seed is certified. If the actual tape has one wrong answer, the discrepancy is at just one pair. Query one endpoint there again: on the actual tape no error remains, while any compatible bad alternative must differ at both sites of some listed pair. A different pair already costs two disagreements; the affected pair costs two after the new correct response. The centered test may return inconclusive when the answers cannot be a transcript of the actual tape. The decision-table replay below proves the stronger nine-attempt minimax yes/no statement too.

## Exact minimax recurrence

A state stores two disjoint sets A and B of legal inputs that incur zero and one disagreements, respectively. On report x use
`A' = A intersect reply-x; B' = (B intersect reply-x) union (A minus reply-x)`.
If all possible inputs have the same output, stop. Otherwise take the minimum, over named probes, of one plus the maximum cost of the two successors. A query with a successor equal to the current state cannot improve feasibility for any finite remaining budget. Rereads are allowed and are counted. An input in A can generate n+1 distinct transcripts of n further binary replies (no wrong reply, or one in each slot); an input in B can generate one. Take one such input per currently possible output class, preferring A. Their transcript sets must be disjoint across outputs, giving the exact safe pruning test used below. This proof uses only the inherited finite decision table; it gives no prime-adjacency or renewal conclusion.

```js
function run(actualOnly=false){
const X=[], Y=new Map(), B=54n;for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++)for(let l=0;l<2;l++){
 const b=[4,2,1][i]+8*[4,2,1][j]+64*[6,5,3][k]+512*[2,1][l],s=["ABC","BBB","BBD"][i][j]+"ABB"[k]+"AB"[l],
 y=actualOnly?(s==="BBB"?"yes":"no"):s, bit=1n<<BigInt(X.length);
 X.push(b);Y.set(y,(Y.get(y)||0n)|bit);
}
const all=(1n<<B)-1n,M=Array.from({length:11},(_,j)=>X.reduce((s,v,i)=>(v>>j&1)?s|(1n<<BigInt(i)):s,0n));
const ys=[...Y.values()],C=new Map();
function cols(x){if(!x)return 0;let o=C.get(x);if(o!==undefined)return o;let m=0;for(let i=0;i<ys.length;i++)if(x&ys[i])m|=1<<i;C.set(x,m);return m;}
function pc(n){let k=0;while(n){n&=n-1;k++;}return k;}
function weight(A,D,n){const x=cols(A),y=cols(D);return (n+1)*pc(x)+pc(y&~x);}
let F=new Map,U=new Map,calls=0,cuts=0,root=-1;
function has(A,D,n,top=false){
 calls++;const x=cols(A),y=cols(D),u=x|y;if((u&(u-1))===0)return true;
 if((n+1)*pc(x)+pc(y&~x)>2**n){cuts++;return false;}
 const k=A|(D<<B),lo=F.get(k)||0,up=U.get(k)||99;if(lo>=n)return false;if(up<=n)return true;
 const cand=[];
 for(let j=0;j<M.length;j++){
  const m=M[j],no=A&~m,yes=A&m,dno=(D&~m)|yes,dyes=(D&m)|no;
  if((no===A&&dno===D)||(yes===A&&dyes===D))continue;
  let w0=weight(no,dno,n-1),w1=weight(yes,dyes,n-1);
  if(Math.max(w0,w1)>2**(n-1))continue;
  cand.push({j,no,yes,dno,dyes,w0,w1});
 }
 cand.sort((x,y)=>Math.max(x.w0,x.w1)-Math.max(y.w0,y.w1));
 for(const {j,no,yes,dno,dyes,w0,w1} of cand){
 if(w0>=w1?has(no,dno,n-1)&&has(yes,dyes,n-1):has(yes,dyes,n-1)&&has(no,dno,n-1)){
 U.set(k,Math.min(up,n));if(top)root=j;return true;
 }}
 F.set(k,Math.max(lo,n));return false;
}
for(let n=1;n<=11;n++){const ok=has(all,0n,n,true);if(ok)return {n,root,calls,cuts,outputs:ys.length};}
throw Error("upper 11 failed");
}
if(run(true).n!==9||run(false).n!==10)throw Error("frontier");
```
