# Rule 30's row code is sharply repetition-limited for one error

Consider a Rule 30 row grown for any integer t≥0 from an arbitrary input in w≥3 given sites with zeros elsewhere. A fixed bank reads marked output coordinates, with repetitions allowed. Faults are per read slot (repeating a corrupt stored cell is not assumed to repair a physical cell). To tolerate worst-case e wrong bits and s erased slots, the usual necessary and sufficient minimum Hamming distance is δ=2e+s+1. The exact minimum cost is δw for δ=1,2,3 at all times; furthermore it is δw for every δ at all even times. In particular, one erasure costs 2w, and one wrong reading or two erasures cost 3w. No sampling model or center-column assumption is involved.

Use inward numbering from the right rim and F(x)=x XOR ((x<<1) OR (x<<2)). The pairs with low triples {2,3} and {5,6} alternate, and each pair agrees in every higher coordinate forever, as in the mandatory-rim proof. Translation forces at least δ copies of each coordinate 0,…,w−3. For even t start with {2,3} and shift w−2: its two inputs fit and the outputs differ only at coordinate w−2. Thus w−1 coordinates must each be read δ times. The pair of inputs differing only at the highest bit agrees on all those coordinates by triangularity, so needs δ additional slots. Repetition of the width-w right window gives equality.

For odd t neither a three-slot distance-two fringe nor a five-slot distance-three fringe can work. The proof uses two restrictions, each with four rows. In a binary length-three four-word code of distance at least two, all coordinates are balanced and all three nontrivial balanced partitions occur: the six distances sum to at least 12, with at most four per column, hence each distance is exactly two. For length five and distance at least three, append the parity bit: the six extended distances are each at least four, and sum to at most 6·4. Equality forces every original coordinate to be balanced and every extended distance to be four. In either problem an encoding of four rows using at most two balanced partition types would instead require at least 2δ slots: one pair of inputs can differ only in the first type, another only in the second. Fewer than lengths three or five could be padded by a repeated coordinate, so ruling out these lengths suffices.

Shift the width-three representatives x∈{0,…,7} by w−3. The two restrictions use x=0,2,4,6 and x=1,3,5,7 respectively. Within each of them the forced rim 0,…,w−3 is constant, and the fringe has the same relative behavior as the width-three fringe j≥1. We claim that every fringe coordinate balanced on both restrictions is of one of just two partition types on the odd restriction; it cannot be the parity type separating {1,7} from {3,5}.

Indeed, at odd time the four odd representatives have low triples respectively (7,5,3,1), by the two-cycle modulo eight. This immediately excludes that type for j=1,2. For j≥3 use the paired orbit twice: F^t(2) and F^t(3) agree above coordinate 1, and F^t(5) and F^t(6) agree above coordinate 0. Shifting the first pair, F^t(4) and F^t(6) agree above coordinate 2. A balanced even-restriction reading therefore separates the equal pair {4,6} from {0,2}. In particular F^t(2)_j and F^t(6)_j differ. By the two cross-restriction equalities, F^t(3)_j and F^t(5)_j differ too, excluding the parity type on the odd restriction. This proves the claim at every j.

For δ=2 or 3 the required shorter fringe code would use only readings balanced on both restrictions, but then has only two partition types on the odd restriction. The two-type lower bound contradicts its length. Add the mandatory copies on the rim to get δw. The upper bound is literal repetition of the right-aligned decoder. For δ≥4 at odd t the argument does not classify the optimum.

There is also an exact description at every even time for arbitrary δ. Use precisely δ copies of coordinates 0,…,w−2, and distribute the remaining δ slots among fringe coordinates that distinguish *every* pair of inputs with fixed lower w−1 bits and opposite top bit. These are exactly the permissible last slots in a minimum noiseless bank. Consequently for w≥16 and even 2≤t≤256, the preceding two-fringe classification gives exactly δ+1 optimal multiset banks: split the δ remaining reads arbitrarily between the top coordinate of the right window and the extreme left coordinate.

## Replay: bridge and restrictions for 512 steps

```js
const assert=(b)=>{if(!b)throw Error("failure");};
const count=n=>n.toString(2).replaceAll("0","").length;
const F=x=>x^(x<<1n|x<<2n);
let xs=Array.from({length:8},(_,j)=>BigInt(j));
for(let t=0;t<=512;t++){
 if(t%2===0)assert((xs[2]^xs[3])===1n);
 else{
  assert((xs[2]^xs[3])===3n && (xs[5]^xs[6])===1n);
  for(let j=1;j<=2*t+2;j++){
   const val=k=>Number(xs[k]>>BigInt(j)&1n);
   const a=[0,2,4,6].reduce((s,k,l)=>s|(val(k)<<l),0);
   const b=[1,3,5,7].reduce((s,k,l)=>s|(val(k)<<l),0);
   assert(count(a)!==2||count(b)!==2||(b!==6&&b!==9));
  }
 }
 xs=xs.map(F);
}
```
