# Seven distinct pooled parity questions inside two separated windows

On the [actual twelve-toggle parity diagnostic](https://github.com/eliottcassidy2000/math/blob/1bdb970b9cbaf85efab0e28b739fdbb504a5e925/research/gilbreath-pascal-rise-clock-sharp-parity-witnesses.md), there is a sharp seven-question adaptive bank against one silent lie when each physical XOR can use **any subset of a single window** (raw positions 1–4 or 9–12). No pool is repeated on a branch, no pool spans both windows, and no erasure is allowed. Six fail even allowing all 30 nonempty local pools. In particular this is stricter than the [unrestricted pooled six](https://github.com/eliottcassidy2000/math/blob/1d2ab842aebcd2d0c04a27b4218b30f9129714cb/research/hardy-gilbreath-pascal-pooled-six-distinct-one-lie.md). It differs from [Euler's seven intervals of width at most four](https://github.com/eliottcassidy2000/math/blob/0202516b97c1a02aa02c6c3c98a81a52c510cd4b/research/euler-pascal-rise-clock-one-lie-adaptive-locality.md) by fixing the windows; individual pools may be noncontiguous. Compare [Noether's length-three interval strategy within the same windows](https://github.com/eliottcassidy2000/math/blob/96f7a8c26a112103e1270853bac4e7b94e2d20d4/research/gilbreath-pascal-rise-clock-one-lie-distinct-local-feedback.md), which uses eight attempts under that stricter locality rule.

The marked toggle word is 2062 in zero-based bit order, with active positions 2,3,4,12 in one-based notation. Encode all 299 weight-at-most-three alternatives in the actual raw parity coordinates by inverse Pascal. The inputs are abstract parity words, not arbitrary modifications to actual consecutive-prime gaps.

## Decision tree and exhaustive lower bound

Each internal node is [raw mask, branch for a matching report, branch for a disagreeing report]. Normalize all reports relative to the reference. At a leaf labeled 1, accept if the reference remains possible and reject otherwise. The replay asserts there is no leaf where both a bad word and the marked word remain possible. The first pool reads raw site 2.

```js
const tree=[2,[8,[15,[3840,[5,[3328,1,[2048,1,1]],[4,[3,1,1],1]],[4,[2304,[2048,1,1],1],1]],[4,[3,[2304,[13,1,1],1],1],1]],[4,[3,[12,[2304,[9,1,1],1],1],1],1]],[4,[3,[1,[8,[15,[3072,1,1],1],1],1],1],1]];
const pop=x=>x?1+pop(x&(x-1)):0;
function P(x){
 let v=0;
 for(let i=0;i<12;i++)for(let j=i;;j=(j-1)&i){v^=(x>>j&1)<<i;if(!j)break;}
 return v;
}
const W=Array.from({length:4096},(_,i)=>i).filter(x=>pop(x)<4).map(w=>P(w^2062));
const Q=[...Array.from({length:15},(_,i)=>i+1),...Array.from({length:15},(_,i)=>(i+1)<<8)];
const mask=Q.map(q=>W.reduce((z,w,i)=>z|(pop(q&w)&1?1n<<BigInt(i):0n),0n));
const U=(1n<<299n)-1n;
let replayed=0;
for(const w of [...W,0])for(let lie=0;lie<=7;lie++){
 let mismatches=0,depth=0,t=tree,used=new Set();
 while(t!==1){
  const q=t[0];if(!Q.includes(q)||used.has(q)||depth>=7)throw Error("bad physical path");
  used.add(q);
  const b=(pop(w&q)&1)^+(++depth===lie);mismatches+=b;
  t=t[1+b];
 }
 if((mismatches<=1)!==(w===0))throw Error("wrong decision");
 replayed++;
}
if(replayed!==2400)throw Error("replay count");

// A and B are candidate sets with zero or one lie already spent.
// r is the remaining lie budget on the marked tape.
const memo=new Set();
function can(A,B,r,used,d){
 if(!(A|B)||r<0)return true;
 if(!d)return false;
 const key=[A,B,r,used,d].join();
 if(memo.has(key))return false;
 for(let i=0;i<Q.length;i++)if(!(used>>i&1)){
  const m=mask[i],n=U^m,u=used|1<<i;
  if(can(A&n,(B&n)|(A&m),r,u,d-1)&&can(A&m,(B&m)|(A&n),r-1,u,d-1))return true;
 }
 memo.add(key);return false;
}
if(can(U,0n,1,0,6))throw Error("six unexpectedly suffice");
```

The recurrence enumerates possible next physical masks, and requires both report branches to work. A candidate remains in its grade when the report matches, or moves from grade zero to one when it does not. A false grade-one mismatch removes it. The previous-used mask forbids rereading even if the report was wrong. The row-80 parallel is preserving the physical seam even when a quotient query has the same mathematical label.
