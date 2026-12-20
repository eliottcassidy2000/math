# Two wrong interval replies need nine distinct attempts at row 161

Hold the actual 2,097,152-gap fixture, inherited ten prime tests, and standard bands and parities fixed. A query asks whether an interval sum matches the actual tape modulo 3. Distinguish the actual tape from every nonbinary alternative at row 161; a different tape with the correct row need not be accepted. No interval may be used twice.

- With **two silently wrong replies**, the exact adaptive budget is **nine distinct attempts**. In comparison, [eight attempts suffice with rereads](https://github.com/eliottcassidy2000/math/blob/5a73d0fa2b8f6f511f4583960aee5822bc60ea20/research/littlewood-gilbreath-two-million-adaptive-any-interval-faults.md) and [twelve fixed distinct intervals are necessary](https://github.com/eliottcassidy2000/math/blob/cedc9fe5852cf9a27e8a8a401c8e5893c6eccba8/research/shannon-gilbreath-distinct-interval-mixed-fault-sharp-triangle-core.md).
- With **one silently wrong reply plus two announced erasures**, the exact budget is **eight distinct attempts even allowing arbitrary cut locations**. [Euclid's six-cut result](https://github.com/eliottcassidy2000/math/blob/3cc53e3206b316246153b799700a979b03284f6e/research/euclid-gilbreath-six-cut-mixed-fault-eight-adaptive-twelve-fixed.md) gives the upper bound; seven attempts suffice with rereads by the general formula. The lower computation here removes the restriction to those six named cuts.

## Finite proof

**Lower model.** Use the [actual 16-tape cube](https://github.com/eliottcassidy2000/math/blob/e092a069dbd6139b6e3f635efb17dd119acea57b/research/erdos-gilbreath-row161-one-wrong-one-erased-seven-distinct-intervals.md): four independently selectable endpoint-balanced bad pairs. All 15 nonempty combinations give a nonbinary row. The modified cut sets are singleton A,C,D and the three-cut B range, with normalized signs (−1,−1,+1,+1) in A,B,C,D order. Any other cut has zero displacement on this cube. All comparisons involving B or the neutral mark may be repeated without limit in the lower game, a relaxation in the observer's favor. Only the three comparisons among the singleton cuts A,C,D have limited multiplicity (one each) for a distinct-interval bank. Constant queries can be simulated internally and discarded. The exhaustive minimax test fails at depth 8 for two wrong bits and at depth 7 for one wrong bit plus two erasures, even in this relaxed game.

**Upper model.** Use all intervals among A,B1,B2,B3,C,D as in Euclid's six-cut chart. The one-sided signs of each cut hold over the full linked-path family. B1–B3 are monotone from −1 to zero since the actual intervening half-gaps 3 and 15 are the lower band choices. Allow all 32 assignments consistent with just these restrictions. The [alternate clean banks](https://github.com/eliottcassidy2000/abstract-structures/blob/3ac14e9d3572a23585f0889fc668ca9de42b5e13/abstract-concepts/gilbreath-two-million-two-intervals-mixed-erasure.md) prove that a tape with A=C=D=0 and any of the B marks zero is good. The enlarged 32-state game therefore suffices for the upper proof. The recursion below constructs a depth-nine strategy using only distinct edges. Opposite signs are not treated as interchangeable; same-sign cuts can cancel exactly when their displacements agree.

**Belief recurrence.** A[j] is the mask of candidate patterns that have disagreed with exactly j observed bits. On a report whose truthful set is Z, replace A[j] by (A[j]∩Z)∪(A[j−1]∖Z), taking A[−1] empty. An erasure spends an interval and one erasure, leaving the hypothesis masks unchanged. An answer is decided when the actual mask bit or every bad-state bit has disappeared. Trying each available interval and requiring every allowed reply to succeed is an exact minimax recursion. This is certification relative to the marked actual row; do not interpret it as reconstructing all legal rows, a statement about arbitrary query predicates, or a result on infinite primes.

## Replay

```js
const pairs=k=>Array.from({length:k},(_,i)=>Array.from({length:k-i-1},(_,j)=>[i,i+1+j])).flat();
function solve(n,s,edges,bad,once,h,t,e,model=null){
const all=(1n<<BigInt(1<<n))-1n;
const col=edges.map(([i,j])=>{let m=0n;for(let z=0;z<1<<n;z++)if(s[i]*(z>>i&1)!==s[j]*(z>>j&1))m|=1n<<BigInt(z);return m});
let mem=new Map(),pick=new Map();
function win(A,Q,h,e){
 let U=A.reduce((z,a)=>z|a,0n);if(!(U&1n)||!(U&bad))return true;if(h<=0)return false;
 const k=[...A,Q,h,e].join();if(mem.has(k))return mem.get(k);
 for(let q=0;q<edges.length;q++)if(!(Q>>q&1)){
 let R=once[q]?Q|(1<<q):Q,m=col[q];
 if(e&&!win(A,R,h-1,e-1))continue;
 if([m,~m].every(z=>win(A.map((a,i)=>(a&z)|((A[i-1]??0n)&~z)),R,h-1,e))){
   mem.set(k,true);pick.set(k,q);return true;
 }
 }mem.set(k,false);return false;
}
const ans=win([model??all,...Array(t).fill(0n)],0,h,e);
return {ans,states:mem.size};
}
const lo=pairs(5),hi=pairs(6);
let bad=0n,mono=0n;
for(let b=0;b<64;b++){
 if((b&49)||(b&14)===14)bad|=1n<<BigInt(b);
 if([0,2,6,14].includes(b&14))mono|=1n<<BigInt(b);
}
function lower(h,t,e){return solve(4,[-1,-1,1,1,0],lo,65534n,lo.map(([i,j])=>i!==1&&j!==1&&j!==4),h,t,e);}
function upper(h,t,e){return solve(6,[-1,-1,-1,-1,1,1],hi,bad,hi.map(()=>true),h,t,e,mono);}
if(lower(7,1,2).ans || lower(8,2,0).ans || !upper(9,2,0).ans)throw Error("bound");
console.log(lower(7,1,2),lower(8,2,0),upper(9,2,0));
// false (6,149 states), false (28,398), true (67,098)
```
