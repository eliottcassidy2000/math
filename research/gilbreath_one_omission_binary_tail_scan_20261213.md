# Exact one-prime omission search by compressing each binary tail

The [prime-3 shelf scan](https://github.com/eliottcassidy2000/abstract-structures/commit/9616451f20d47be3dc934bb346fc32e4f8163dec) tests equality of all terminal heights between the parity bit and the true half-gap. The [skipped-prime obstruction](https://github.com/eliottcassidy2000/abstract-structures/commit/2f2da3974109449eb024d38551b942d04a7e492a) shows that these equalities, even on all prefixes, need not certify a binary final apex. The [omission frontier](https://github.com/eliottcassidy2000/math/blob/e200ff1bc1571dc48f6d3cdd71312334ca671792/research/gilbreath-prime-omission-frontier-for-terminal-shelf-merging.md) tested one omission through 3,677 and found a four-omission genuinely post-merge failure at 79. Here is a faster exact update, a longer one-omission search, and a parity-preserving reinsertion audit. No result on unrestricted consecutive primes is claimed.

## Bit-parallel update after the integer work is done

Write a right-edge tape as an exact finite integer prefix ending at its last height above one, and a binary suffix with its length. With new half-gap g start the true height at g and the separate parity shelf at [g mod 2,g] with stride two. Apply all integer folds literally. On the binary suffix continue literal folds until the shelf is a singleton and the true height is 0 or 1. Once those two events occur, every subsequent comparison is XOR, so the remaining output bits are the running prefix XORs of the driver bits, translated by the current height.

For little-endian bits, compute these running sums by sequential XOR-shifts by 1,2,4,…, then truncate. At each shift the sum doubles the previous back-window, and after the last shift every output has the complete prefix sum. The time coordinate and marked partial height are essential: applying the binary operator early would lose the escape 0→4. A processed prefix with an unresolved shelf is discarded only for the all-prefix-merge test; if it has already failed a required property no later endpoint can qualify under that definition.

## What the exact scan found

* Among the first 1,600 primes starting at 3, through **13,513**, no list formed by omitting exactly one interior prime had every shelf merged, every proper apex binary, and a nonbinary final apex. This is a finite check, not a bound for arbitrary primes. There are 1,269,634 tested edited extensions. The five paths discarded for a prior unmerged shelf were (omitted prime, earliest unmerged endpoint, its apex): (5,7,2), (7,11,2), (11,13,2), (23,29,2), (31,41,0). The other 1,593 single omissions give fully merged, binary prefixes through the last prime. In particular the final height alone cannot justify accepting an omitted-31 path: an earlier zero had not coalesced.
* Within the short at-most-five-omission scan through 113, the earliest qualifying endpoints by exact omission count 2,3,4,5 are respectively 73,31,61,53. The first three examples at these endpoints have already-singleton terminal shelves, not genuine nontrivial final joins. The earliest genuinely nontrivial final join followed by failure is at 53 for five omissions and at 79 for four; the short search does not claim global minimality in the number of omissions (see the separate frontier).
* For the 79 example omit 19,47,53,71. Here is the reinsertion audit; tick zero is the terminal half-gap, 'last hot' means final driver ≥2, and the number of later ones is counted after that marked tick:

```
reinsertion    merge tick   final apex   last hot tick/height   later ones
none                  5             2                  8/4             2
19                    5             2                 16/2             0
47                    4             0                  3/2             6
53                    7             0                  5/2             6
71                    2             0                  9/2             4
```

Every successful repair here keeps the final parity **even**, unlike a repair that merely switches it to odd. Reinserting 47 or 53 puts the join after the last hot tick; reinserting 71 still permits a post-join escape but supplies a cooling suffix. Reinserting 19 is not a repair; some proper prefixes fail and the terminal apex is unchanged. This is the repair-versus-prevention distinction in the [integer cooling-deadline scan](https://github.com/eliottcassidy2000/math/blob/9455c4b1dd5cf3088827af9ae12b6cfc5c8f59fc/research/hadamard_gilbreath_exact_cooling_deadline_20261213.md), now with parity held fixed among the repaired final apices.

## Replay (exact integer arithmetic)

The tape is checked against literal folding on 40,000 deterministic mixed-height appends. For the long scan, run:
```js
function append(state,p) {
 const g=(p-state.last)/2;
 let x=g,a=g%2,b=g,t=0,merge=a===b?0:null,tail=state.tail,m=state.m;
 let hot=[],bits=0n,bit=1n,j=0,last=0;
 function emit(){if(x<=1){if(x)bits|=bit;bit<<=1n;j++;}else{
   while(j){hot.push(Number(bits&1n));bits>>=1n;j--;} bits=0n;bit=1n;hot.push(x);}}
 function put(c){x=Math.abs(x-c);t++;if(merge===null){
   let l=c<a?a-c:c>b?c-b:(c-a)%2,U=Math.max(Math.abs(a-c),Math.abs(b-c));a=l;b=U;if(a===b)merge=t;}
   emit();}
 emit();
 for(let c of state.hot)put(c);
 while(m&&(x>1||merge===null)){put(Number(tail&1n));tail>>=1n;m--;}
 if(m){
   let z=tail;
   for(let i=1;i<m;i*=2)z^=z<<BigInt(i);
   const mBig=BigInt(m),mask=(1n<<mBig)-1n;
   z&=mask;if(x)z^=mask;
   bits|=z<<BigInt(j);j+=m;x=Number(z>>BigInt(m-1));
 }
 return {last:p, hot, tail:bits,m:j,merge,x,g,d:state.d};
}
const P=[];
for(let p=3;P.length<1600;p+=2) if(P.every(q=>q*q>p||p%q))P.push(p);
let S=[],orig={last:3,hot:[],tail:0n,m:0,d:null},carry=null;
let tries=0,discarded=[];
for(let p of P.slice(1)){
 if(carry)S.push(carry);
 carry={...orig,d:p};
 const next=[];
 for(const a of S){
  const q=append(a,p);tries++;
  if(q.merge===null){discarded.push([q.d,p,q.x]);continue;}
  if(q.x>1)throw Error([p,q.d,q.x,q.merge].join());
  next.push(q);
 }
 S=next;orig=append(orig,p);
 if(orig.merge===null||orig.x>1)throw Error("consecutive baseline");
}
if(tries!==1269634||discarded.length!==5||S.length!==1593||P.at(-1)!==13513)
 throw Error("census mismatch");
console.log(discarded);
```

For the small search, scan primes in increasing order until 113; a state has the current tape, last retained prime and list of skipped primes. At each prime branch into skip (up to five skips, never skip 3) and retain (the append above). On retain, do not extend a state after an unmerged shelf or a nonbinary apex; record the latter only if the shelf merged. A skip alone cannot be a new endpoint. This pruning yields 164,935 tested retained extensions and does not prune any candidate before its first qualifying failure.
