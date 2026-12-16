# Fixed cooling summaries hide exponentially many exact Gilbreath wall maps

The [backward logarithmic record certificate](https://github.com/eliottcassidy2000/math/blob/96d4ada2997ffad20ed52c7ada35af4f502b36f1/research/gilbreath-odd-fold-all-output-levels-logarithmic-records.md) determines the highest input for every output. It does not determine the full transfer, even with the *entire* fiber-size histogram and all lowest inputs added. Here the sharp per-control threshold for exponentially many different maps is 6 in full even units, or 3 in half units.

Write the odd incoming height as h=2n+1 and the even control as 2a. In half units use the fold f_a(n)=max(n−a,a−n−1), and apply a packet in its written order.

## A binary word hidden from every output census

Use the two half-control packets

    A=(3,1,2,2,2),    B=(2,2,3,1,2).

Each has charge 10 and the same multiset. Their outputs for inputs n=0 through 9 are respectively

    A: 0 1 1 1 1 0 0 1 1 0
    B: 0 1 1 0 0 1 1 1 1 0.

For n≥10 both subtract 10. These two rows follow by five applications of the fold. Each packet fixes the states 0 and 1. Thus an m-packet word on {A,B} has its exact transfer on the interval [10i,10i+9] given by row i, for i=0,...,m−1: preceding packets only subtract their charges, and subsequent packets fix the output bit. In particular input 10i+3 recovers the ith packet, giving 2^m different functions.

Yet all these functions have the same total 10m, the same multiset of 5m controls, the same defect 1, and exactly the same entire output histogram and smallest/largest preimages. In the charged interval [0,10m], zero occurs 4m+1 times (first 0, last 10m), and one occurs 6m times (first 1, last 10m−2). On the tail n>10m the functions all agree. In full units the histogram therefore distinguishes neither the locations of inputs sent to 3 nor the exact transfer needed at a named join. Any lossless description of the full map takes at least m bits in the worst case even with all those summaries supplied for free. Storing the original packet takes O(m) bits for this fixed alphabet. This is the [named-address distinction](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/exact-vs-noisy-traces) in a concrete Gilbreath fold; the histogram is not an address.

## Why no smaller cap has that much freedom

If all half-controls are at most 2, discard zeros. If no ones occur, the packet is all twos and its charge determines the map. Otherwise let t be the number of twos after the *last* one, and let P be the charge of the portion before that one, so S=P+1+2t. For n<P, either every earlier step subtracts (impossible since the total would go negative), or there has been a reflection. Once a reflection happens the state belongs to {0,1}, which is invariant under both controls. At n=P and P+1, the prefix only subtracts and leaves 0 and 1 respectively. Hence the last one resets every n≤P+1 to zero, after which t twos interchange 0 and 1 precisely t times. For larger n the prefix and last one only subtract P+1, and only the tail of t twos is left. The map is determined by S, t, and the presence of a one. At fixed S there are only O(S) such maps, requiring O(log(S+2)) bits. Thus the threshold of three half-units is genuine.

## How these controls relate to a difference triangle

Any prescribed finite sequence of positive left-edge half-controls a_0,...,a_r occurs as the left edge of a finite absolute-difference triangle of positive integers. Start from the singleton a_r. When the current row is v, reconstruct its parent by starting at the prescribed previous left entry and taking successive *positive* increments v_i. The parent has D equal to v, and iteration yields the required base half-gap word. This gives actual triangular dependencies, not just an abstract fold list. It does not keep the base gaps small or make the template consecutive primes. Scaling all controls and inputs by a common odd wheel product preserves the full odd fold and makes the base prime-offset template admissible; a prime-tuple conjecture plus composite guards would then be needed for consecutive-prime realization. That scaled version no longer has cap six. None of these constructions identifies the controls on the leading wall at prime 2.

## Replay

~~~js
const a=[3,1,2,2,2], b=[2,2,3,1,2];
const f=(w,n)=>w.reduce((x,c)=>Math.max(x-c,c-1-x),n);
let checks=0;
for(let m=1;m<=10;m++)for(let bits=0;bits<(1<<m);bits++){
 const w=Array.from({length:m},(_,i)=>bits>>i&1?b:a).flat();
 let y=0,max=-1,min=-1;
 for(let n=0;n<=10*m;n++){
  const v=f(w,n);
  if(v===1){y++;max=n;if(min<0)min=n;}
  else if(v!==0)throw Error("image");
 }
 if(y!==6*m||max!==10*m-2||min!==1)throw Error("summary");
 for(let i=0;i<m;i++)if(f(w,10*i+3)!==1-(bits>>i&1))throw Error("decode");
 checks++;
}
if(checks!==2046)throw Error(checks);
~~~
