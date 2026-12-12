# Prime half-gap cones capped at five become binary by depth 46

**Proved finite-wheel theorem for actual primes.** Take any block of consecutive primes all greater than 47 such that its normalized half-gaps are in \(\{1,2,3,4,5\}\). Every apex at depth at least **46** whose whole cone lies in the block is binary. There is an admissible 46-gap word with apex 2 at depth 45, so depth 46 is sharp under residue admissibility alone. In particular it is sharp for arbitrarily large consecutive prime blocks conditional on the prime \(k\)-tuple conjecture. Unbounded prime gaps keep this from proving Gilbreath globally.

This extends [Ramanujan's cap-five pentagon reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1797062014349819) using a synchronized two-lane wheel matrix. We give the exact finite gates and a standalone replay.

## The pentagon removes height three by depth 31

Let \(Dg\) be the absolute adjacent-difference row. The raw gaps are positive and at most five, hence \(Dg\le4\). A 4 at depth two would force its raw three-gap cone into \(\{1,5\}\) by the maximum-parentage argument after subtracting 1 from the raw seed. But for actual primes above 3 the nonzero half-gap residues modulo 3 must alternate signs (the two underlying nonzero residues alternate). Thus such a window has alternating 1 and 5, gives a constant first row, and cannot give depth-two 4. In particular \(D^2g\le3\) everywhere.

If a depth-31 value were 3, the relevant length-30 segment in row two would lie in \(\{0,3\}\) by maximum rigidity from [Chase–Hunter–Tao](https://arxiv.org/abs/2607.08712). The length-31 parent in row one would lie in a single class modulo 3 and contain two different values (it must produce a 3). Under the cap four it is therefore in \(\{0,3\}\) or \(\{1,4\}\). In the first case the raw gaps are all congruent modulo three. Nonzero half-gap classes can occur at most once in such a word by prime residue avoidance, and the zero class here consists of 3 alone, so neither yields the desired apex. In the second case the 32 raw gaps form a walk on the pentagon with edges \(|g_{i+1}-g_i|\in\{1,4\}\).

On the wheel \(3\cdot5\cdot7\cdot11\cdot13\cdot17\) in normalized prime coordinates \(x=(p-1)/2\), mark an edge \(x\to x+g\) if \(1\le g\le5\) and the endpoints pass the wheel. Gaps exceeding five in the ordered eligible coordinates split the wheel into finite acyclic pieces. The pentagon lift remembers the incoming gap as its five-state phase. The replay enumerates exactly two length-32 words through this product. Neither passes the remaining prime congruences (only odd primes \(\le33\) can obstruct a list of 33 points by covering all starting residues). Hence row 31, and therefore all deeper rows, are bounded by two.

## The two-lane Pascal constraint removes height two by depth 46

A depth-46 apex equal to 2 would force its complete row-31 ancestor segment into \(\{0,2\}\). Since 31 has five one-bits, every coefficient in its binary Pascal row is 1. Its parity on the raw window starting at \(i\) is therefore
\[
 \sum_{k=0}^{31} g_{i+k}\pmod2
     = (p_{i+32}-p_i)/2\pmod2.
\]
Thus \(x_{i+32}\equiv x_i\pmod2\) for \(0\le i\le15\) in the 47-gap raw cone. This is the only row-31 information used for the search; the literal apex is checked at the end.

Here is the synchronized matrix computation. In a finite wheel piece take the join \(s=x_{32}\). The first lane runs from \(x_0\) to \(s\), and the second from \(s\) to \(x_{47}\). Initialize first-lane starts of the same parity as \(s\) that have a path of precisely 32 edges to \(s\). Advance the two lanes simultaneously for 15 updates, requiring their gap labels to have the same parity, and then complete the remaining 17 edges of the first lane. This is the product graph \(A_0\otimes A_0+A_1\otimes A_1\) for the even and odd gap adjacency matrices, with a marked gluing vertex. Backward exact-length reachability to \(s\) prunes states without removing any legal word. The bounded wheel pieces handle all placements because a gap at most five cannot cross a larger wheel break. Adding one wheel period to all normalized coordinates does not change the parity comparisons. For the remaining primes retain a gap word only if its partial sums omit some residue for each of them.

The executable search gives 1,270,166 wheel paths, 1,181,556 different 47-gap words, and 84,296 surviving full residue admissibility checks. Every survivor has literal apex at most 1. Therefore row 46 is binary, and XOR closure makes all later descendants binary as well.

## Sharp witness

The 46-gap word
\[
\texttt{5123432151545151545154545433243533432123151215}
\]
has ordinary span 292, apex 2 at depth 45, and passes every prime congruence. The modulus two is automatic for the odd positions; only odd primes up to 47 need testing, because there are only 47 marked positions. To see the conditional consecutive-prime consequence, assign each unwanted intermediate position its own auxiliary prime larger than the span, and use CRT to make it composite. The chosen 47 positions remain admissible for the resulting linear forms: at each auxiliary prime no chosen position is killed, and at the other primes multiplication by the CRT step preserves original admissibility. The prime \(k\)-tuple conjecture on these forms gives arbitrarily large realizations as consecutive primes. No unconditional occurrence of the witness is asserted.

## Exact replay


```js
function components(P){
 const W=P.reduce((x,y)=>x*y,1),ok=new Uint8Array(W);ok.fill(1);
 for(const p of P)for(let i=(p-1)/2;i<W;i+=p)ok[i]=0;
 let start=-1,last=-1;for(let i=0;i<W;i++)if(ok[i]){if(last>=0&&i-last>5){start=i;break;}last=i;}
 if(start<0)throw Error('uncut');
 const comps=[];let a=[];
 for(let i=start;i<start+W;i++)if(ok[i%W]){
  if(a.length&&i-a.at(-1)>5){if(a.length>=33)comps.push(a);a=[];}
  a.push(i);
 }
 if(a.length>=33)comps.push(a);return {W,comps};
}
function pent(v,pay){
 const n=v.length, adj=v.map((x,i)=>{const a=[];for(let j=i+1;j<n&&v[j]-x<=5;j++)a.push(j);return a;});
 const memo=Array.from({length:33},()=>new Int8Array(n*6));
 function ok(i,last,k){
  if(!k)return true;
  if(i+k>=n)return false;
  const at=6*i+last,z=memo[k][at];if(z)return z>0;
  for(const j of adj[i]){
   const x=v[j]-v[i],f=Math.abs(x-last);
   if((!last||f===1||f===4)&&ok(j,x,k-1)){memo[k][at]=1;return true;}
  }
  memo[k][at]=-1;return false;
 }
 const path=[];
 function walk(i,last,k){
  if(!k){pay(path.slice());return;}
  for(const j of adj[i]){
   const x=v[j]-v[i],f=Math.abs(x-last);
   if((!last||f===1||f===4)&&ok(j,x,k-1)){path.push(x);walk(j,x,k-1);path.pop();}
  }
 }
 for(let i=0;i<n-32;i++)if(ok(i,0,32))walk(i,0,32);
}
function enumerate(v,H,emit){
 const n=v.length,adj=v.map((x,i)=>{let out=[];for(let j=i+1;j<n&&v[j]-x<=5;j++)out.push(j);return out;});
 for(let s=32;s<n-H;s++){
  const can=Array.from({length:33},()=>new Uint8Array(n));can[0][s]=1;
  for(let k=1;k<=32;k++)for(let i=s-k;i>=0;i--)can[k][i]=+adj[i].some(z=>can[k-1][z]);
  const mem=Array.from({length:H},()=>new Int8Array(n*n));
  function possible(l,i,j){
   if(l===H)return !!can[32-H][i];
   const ij=i*n+j;if(mem[l][ij])return mem[l][ij]>0;
   for(const u of adj[i])if(can[31-l][u])for(const w of adj[j])if(!(((v[u]-v[i])^(v[w]-v[j]))&1)&&possible(l+1,u,w)){mem[l][ij]=1;return true;}
   mem[l][ij]=-1;return false;
  }
  const a=[],b=[];
  function bridge(k,i){
   if(!k){emit(a.concat(b));return;}
   for(const u of adj[i])if(can[k-1][u]){a.push(v[u]-v[i]);bridge(k-1,u);a.pop();}
  }
  function visit(l,i,j){
   if(l===H){bridge(32-H,i);return;}
   for(const u of adj[i])if(can[31-l][u])for(const w of adj[j])if(!(((v[u]-v[i])^(v[w]-v[j]))&1)&&possible(l+1,u,w)){
    a.push(v[u]-v[i]);b.push(v[w]-v[j]);visit(l+1,u,w);a.pop();b.pop();
   }
  }
  for(let i=0;i<s-31;i++)if(((v[i]^v[s])&1)===0&&can[32][i]&&possible(0,i,s))visit(0,i,s);
 }
}
function admiss(w){
 for(const p of [19,23,29,31,37,41,43,47,53,59,61].filter(p=>p<=w.length+1)){
  let x=0,mask=1n;for(const d of w){x=(x+d)%p;mask|=1n<<BigInt(x);}
  if(mask===(1n<<BigInt(p))-1n)return false;
 }
 return true;
}
function apex(w){const v=w.slice();for(let n=v.length-1;n>=1;n--)for(let j=0;j<n;j++)v[j]=Math.abs(v[j+1]-v[j]);return v[0];}
const {comps}=components([3,5,7,11,13,17]);
const prime=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61];
function full(w){
 for(const p of prime.filter(p=>p<=w.length+1)){
  let x=0,s=new Set([0]);for(const g of w){x=(x+g)%p;s.add(x);}
  if(s.size===p)return false;
 }
 return true;
}
const pwords=[];
for(const v of comps)pent(v,w=>pwords.push(w));
if(pwords.length!==2||pwords.some(full))throw Error('pentagon gate');
let raw=0,legal=0;const seen=new Set();
for(const v of comps)if(v.length>=48)enumerate(v,15,w=>{
 raw++;
 const k=w.join('');if(seen.has(k))return;seen.add(k);
 if(!admiss(w))return;legal++;
 if(apex(w)>1)throw Error('nonbinary upper apex '+k);
});
if(raw!==1270166||seen.size!==1181556||legal!==84296)throw Error('unexpected counts');
const w=[...'5123432151545151545154545433243533432123151215'].map(Number);
if(w.length!==46||!full(w)||apex(w)!==2)throw Error('lower witness');
console.log({pentagon:pwords.map(w=>w.join('')),raw,distinct:seen.size,legal,apex45:apex(w)});
```
