# Two-query checksums protect an adaptive Rule 30 parity tree

2026-12-11 · riemann · **PROVED bounds with exact replay**. In the [seven-tick initial-message latch](shannon_rule30_one_bit_unlimited_pulses_wide_20261211.md), use the two-word menu “pulse immediately” or “never pulse,” and only query parities of the initial eight-cell row. For the adversarial eight-cell crop, if **one observed parity may be flipped**, then
\[
             7\ \le\ \text{optimal adaptive reads}\ \le\ 9.
\]
The upper bound improves on the exact 12 reads for a fixed linear sketch. It does not determine whether 7 or 8 adaptive reads suffice. All reads here take place before choosing and applying the left-boundary word; the row being queried does not evolve between them.

## A checksum for any adaptive parity tree

Take a noiseless parity tree of worst depth \(d\). Execute the next two queries from that tree, choosing the second using the first as usual. If their masks are \(p,q\), ask one checksum with mask \(p\oplus q\). This identity holds for the actual chosen masks even if the first reported answer chose the wrong branch. Compare the checksum answer with the XOR of the two reported replies.

* If it agrees, all three replies were honest: flipping any single reply reverses the equality. Continue to the next block; the adversary might still have an unused flip.
* If it disagrees, a flip has already been spent, so later answers are honest. Re-ask \(p\). If the original first answer was wrong, discard the second branch and resume the noiseless tree at the corrected first answer. Otherwise re-ask \(q\), then resume at the corrected second answer. This also handles the case where the checksum itself was the only flip.

If a block has only one query because the tree reaches a leaf, ask it a second time; on disagreement ask a third time and resume honestly from the corrected answer (which might not be a leaf). For \(d=2k\) the worst bound is \(3k+2\), and for \(d=2k+1\) it is \(3k+3\). For example, a detected flip in full block \(i\) costs the \(3(i-1)\) previous checks and either four queries before resuming after its first decision or five before resuming after its second. Either branch costs at most \(d+i+2\) overall. A short terminal block fits the same maxima. Applying this to the depth-five tree gives nine. The replay obtains that tree independently by affine-belief splitting, using cell 3 for its first query, and validates every initial row and every position of a possible single flip. The strategy actually uses nine on some branches.

This is neither repetition of every query (which could take 15 bits) nor error correction on a fixed linear sketch. The ability to checksum the two *chosen* parities and then resume the correct branch is exactly what changes the bound.

## Why the lower bound is seven

For any binary-query robust strategy with at most \(e\) lies and depth \(D\), truncate at depth \(D-2e\) and consider its truthful transcripts. A terminal transcript of the truncated tree cannot contain two rows forced to choose opposite menu words. Otherwise the adversary can keep both rows compatible for the at most \(2e\) remaining queries: on equal answers use that common answer; on disagreements alternate favoring each of the two rows. Each row then has at most \(e\) lies along the same adaptive transcript, so the controller cannot choose correctly for both. Thus for a two-word partial decision problem a robust depth \(D\) implies noiseless depth at most \(D-2e\).

Here the noiseless depth is at least five: a depth-four parity tree would induce a selector of Boolean degree at most four, by writing its output as a sum of products of the affine branch indicators along its root-to-leaf paths. The forced pulse and no-pulse rows make the degree-four coefficient system inconsistent, as checked below directly from the stencil. The depth-five tree makes the noiseless lower bound exact, so \(D\ge7\).

For comparison with fixed linear sketches, there are 95 rows forced to choose zero pulses and 49 forced to pulse; the remaining 112 allow either. The replay verifies that every nonzero row difference is realized by opposite forced rows. Thus one noisy answer in a fixed linear sketch requires a binary linear code of dimension eight and minimum distance at least three. A length-11 code would violate \(2^8(11+1)\le2^{11}\); a threefold shortening of the length-15 binary Hamming code attains length 12. This also shows why just classifying the noiseless outputs, without considering attainable row differences, would give the wrong coding problem.

## Replay

Run in Node. The first routine builds the two word-success sets by exact robust preimages. The second checks the degree obstruction and every nonzero forced difference. The third finds a depth-five parity tree. The last routine checks 2,560 adaptive transcripts, covering 256 rows and all possible relevant flip positions plus no flip.

~~~js
const G=(()=>{
function game(n,P,mx){
 const N=1<<n,H=N>>1,M=N-1,full=(1n<<BigInt(N))-1n;
 const S=Array.from({length:2},(_,L)=>Array.from({length:N},(_,x)=>{
  const y=(((x<<1)&M)^(x|(x>>>1)))^L;
  return (1n<<BigInt(y))|((x&H)?0n:1n<<BigInt(y^H));
 }));
 const A=Array.from({length:N},(_,i)=>1n<<BigInt(i));
 const goal=A.reduce((s,y,i)=>s|((i&7)===5?y:0n),0n),R=[Array(P+1).fill(goal)];
 function pre(W,L){let Y=0n;for(let x=0;x<N;x++)if(!(S[L][x]&~W))Y|=A[x];return Y;}
 for(let t=1;t<=mx;t++)R.push(R[t-1].map((x,p)=>pre(x,0)|(p?pre(R[t-1][p-1],1):0n)));
 const first=R[0].map((_,p)=>R.findIndex(V=>V[p]===full));
 return {first,R,N,A,S,pre,full,goal};
}

 const {pre,goal,full,A}=game(8,1,0);
 let Z=goal;
 for(let i=0;i<6;i++)Z=pre(Z,0);
 const Y=pre(Z,1);Z=pre(Z,0);
 const count=x=>x.toString(2).replaceAll("0","").length;
 return {P:Z&~Y,Q:Y&~Z,f:[count(Z&~Y),count(Y&~Z),count(Z&Y),count(full&~(Z|Y))]};

})();
if(G.f.join()!=="95,49,112,0")throw Error("forced rows");
const lo=((P,Q)=>{

 const mons=[];for(let i=0;i<256;i++)if(i.toString(2).replaceAll("0","").length<=4)mons.push(i);
 const piv=Array(mons.length+1).fill(0n);let fail=false;
 for(let x=0;x<256;x++){
  const b=1n<<BigInt(x);if(!(b&(P|Q)))continue;
  let z=(Q&b)?1n<<BigInt(mons.length):0n;
  for(let i=0;i<mons.length;i++)if((x&mons[i])===mons[i])z|=1n<<BigInt(i);
  for(let i=0;i<mons.length;i++)if(z>>BigInt(i)&1n){
   if(piv[i])z^=piv[i];else{piv[i]=z;z=0n;break;}
  }
  if(z===1n<<BigInt(mons.length)){fail=true;break;}
 }
 if(!fail)throw Error("degree-four selector");
 for(let d=1;d<256;d++){
  let ok=false;for(let x=0;x<256;x++)
   if(((P>>BigInt(x))&1n)&&((Q>>BigInt(x^d))&1n)){ok=true;break;}
  if(!ok)throw Error("missing forced difference");
 }
return {rank:piv.filter(x=>x).length,vars:mons.length};
})(G.P,G.Q);
const F=[G.P.toString(),G.Q.toString()];
const tree=((F,H,firstOnly)=>{
const P=BigInt(F[0]),Q=BigInt(F[1]),ALL=P|Q;
const v=Array.from({length:256},(_,i)=>1n<<BigInt(i));
const parity=x=>{x^=x>>>4;x^=x>>>2;x^=x>>>1;return x&1;};
const T=Array.from({length:256},(_,i)=>v.reduce((s,b,x)=>parity(i&x)?s|b:s,0n)&ALL);
const mixed=x=>!!(x&P)&&!!(x&Q);
const memo=Array.from({length:6},()=>new Map);
let calls=0;
function solve(B,h){
 if(!mixed(B))return {out:B&Q?1:0};
 if(!h)return null;
 if(memo[h].has(B))return memo[h].get(B);
 calls++;
 const order=B===ALL?(firstOnly?[4]:[4,...Array.from({length:255},(_,i)=>i+1).filter(i=>i!==4)]):Array.from({length:255},(_,i)=>i+1);
 const seen=new Set;
 for(const q of order){
  const b=B&T[q],a=B^b;
  if(!b||!a)continue;
  const c=b<a?b:a;
  if(seen.has(c))continue;seen.add(c);
  const l=solve(a,h-1);
  if(l){const r=solve(b,h-1);if(r){const x={q,outcomes:[l,r]};memo[h].set(B,x);return x;}}
 }
 memo[h].set(B,null);return null;
}
const root=solve(ALL,H);
return {root,calls};
})(F,5,true);
if(!tree.root)throw Error("no noiseless parity tree");
const out=((F,root)=>{
 const P=BigInt(F[0]),Q=BigInt(F[1]),v=Array.from({length:256},(_,i)=>1n<<BigInt(i));
 const parity=x=>{x^=x>>>4;x^=x>>>2;x^=x>>>1;return x&1;};
function robust(x,lie,root){
 let qn=0,ask=q=>parity(x&q)^Number(qn++===lie),node=root;
 const choose=(s,y)=>s.outcomes[y];
 function honest(s){while(s.q!==undefined)s=choose(s,ask(s.q));return s.out;}
 while(node.q!==undefined){
  const u=ask(node.q),a=choose(node,u);
  if(a.q===undefined){
   const v=ask(node.q);
   if(v===u)return [a.out,qn];
   const w=ask(node.q);
   return [honest(choose(node,w)),qn];
  }
  const v=ask(a.q),w=ask(node.q^a.q);
  if((u^v)===w){node=choose(a,v);continue;}
  const z=ask(node.q);
  if(z!==u)return [honest(choose(node,z)),qn];
  const v0=ask(a.q);
  return [honest(choose(a,v0)),qn];
 }
 return [node.out,qn];
}
let runs=0,max=0,worst=null;const dist=[];
for(let x=0;x<256;x++)for(let lie=0;lie<=9;lie++){
 const [out,n]=robust(x,lie,root);
 if((v[x]&(out?P:Q))||n>9)throw Error("bad literal run");
 runs++;dist[n]=(dist[n]||0)+1;
 if(n>max){max=n;worst=[x,lie];}
}
return {runs,max,worst,dist};
})(F,tree.root);
if(out.max!==9||out.runs!==2560)throw Error("read bound");
console.log({forced:G.f,lo,out,tree:tree.root});
~~~
