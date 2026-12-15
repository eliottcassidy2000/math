# Reordering a Pascal screen: exact memory in the one-run case

Extend the [cut-rank formula](https://github.com/eliottcassidy2000/math/blob/78cc28a7cfda0b0551ff90da706b4b3943ccea5b/research/gilbreath_any_pascal_screen_exact_streaming_cut_rank_20261215.md) for a consistent binary screen of B≥1 consecutive outputs at depth t≥1. Distinguish fixed input order from a read bank that can choose its order; this is not an online promise on prime heights.

**Natural order.** At cut c of its B+t input sites, the left rank is min(c,B) by the distinct leading unit pivots and the right rank is min(B+t−c,B) by the trailing unit pivots. The whole rank is B, so peak live memory is min(B,t) bits. Let d be the largest power of two dividing t. All selected Pascal offsets are multiples of d. Process each residue class modulo d separately, in order within the class. Direct sum of the residue systems and the same pivot calculation give exact peak min(ceil(B/d),t/d) for this order, without requiring a one-run depth.

**One run of ones.** Suppose t/d=2^k−1; put w=2^k. In one residue lane with m≥1 output checks, each check reads a full length-w window. XOR neighboring checks: each new constraint is x_i+x_(i+w)=known, and retain just the first full-window equation. Thus each class modulo w inside this lane has one free bit, identified across all sites in that class up to fixed offsets. There is one global parity of these w bits. This is the four-vertex XOR cancellation of common inputs, but it leaves the actual class labels until their last uses.

For an arbitrary cut let O count classes partially read. Let C and U count completely read and untouched classes respectively. The exact live memory is O+[C>0 and U>0], apart from a rejecting sink. Indeed the partially read class bits must match fixed suffix sites. The aggregate parity of the completed classes carries one extra bit iff there is a completed class and an untouched class: it is then freely choosable and changes the allowed suffix parity. If nobody is untouched the aggregate is forced by the partial class bits, and if nobody is complete its contribution is zero.

If at most two classes contain multiple sites, order the classes consecutively, put those multiple-site classes first and last (put a single such class first), and read all singleton classes between. Peak one bit is optimal: the full-window parity forces at least one bit at a nontrivial cut. If at least three classes contain multiple sites, any order either overlaps two open classes, or must process an open class after one other class is finished and before a third one starts. Either case costs two bits. Consecutive classes always achieve two. Since the lane has m+w−1 sites, the maximum lane reaches three multiple-site classes exactly when w≥4 and ceil(B/d)≥4. Interleaving independent lanes cannot improve the worst individual lower bound: restrict all other lanes to a fixed satisfying input and inherit an order on the one lane. Hence the unrestricted optimum is two in that case, one otherwise.

This can replace a linear memory requirement by one or two bits, but it may require nonsequential physical reads and assumes the binary region. No assertion about the infinite prime wall follows.

## Replay
~~~js
function rank(V){const b=new Map();for(let x of V)while(x){const l=x.toString(2).length;if(!b.has(l)){b.set(l,x);break}x^=b.get(l);}return b.size}
function screen(t,b){return Array.from({length:b},(_,i)=>{let x=0n;for(let j=t;;j=(j-1)&t){x|=1n<<BigInt(i+j);if(!j)break;}return x;});}
function test(t,b,order,mode){
 const rows=screen(t,b),n=t+b;let L=0n,R=(1n<<BigInt(n))-1n,k=0;
 for(const x of order){L^=1n<<BigInt(x);R^=1n<<BigInt(x);const v=rank(rows.map(y=>y&L))+rank(rows.map(y=>y&R))-b;k=Math.max(k,v);if(mode)mode(v,L);}
 return k;
}
let checks=0;
for(let t=1;t<=40;t++)for(let b=1;b<=25;b++){const n=t+b,d=t&-t,O=Array.from({length:n},(_,i)=>i),t0=t/d;
 if(test(t,b,O)!==Math.min(b,t))throw Error("natural");
 if(test(t,b,O.slice().sort((x,y)=>x%d-y%d||x-y))!==Math.min(Math.ceil(b/d),t0))throw Error("lane");
 if((t0&(t0+1))===0){
  let P=[];for(let j=0;j<d;j++){let inds=O.filter(i=>i%d===j),g=Array.from({length:t0+1},(_,r)=>inds.filter((_,i)=>i%(t0+1)===r));let big=g.filter(c=>c.length>1),small=g.filter(c=>c.length===1);
  if(big.length===2)g=[big[0],...small,big[1]];
  P.push(...g.flat());}
 const goal=t0>1&&Math.ceil(b/d)>=4?2:1;
 if(test(t,b,P)!==goal)throw Error("one-run");
 }
 checks++;
}
console.log({checks});
~~~
