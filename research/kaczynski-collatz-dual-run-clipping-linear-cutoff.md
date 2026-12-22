# Linear run-length cutoff for the dual Collatz carry transducer

Improves [the quadratic run-clipping bound](https://github.com/eliottcassidy2000/math/commit/983967feab433f5ba35a0413940b28ba2e24a83c) for the exact all-length join transducer. With e>=1 zero/halving letters fixed, every consecutive run of odds can now be clipped at **7e+6** while preserving the full set of genuine integer join displacements for its own odd count, and the strict coefficient-no-drop predicate. This is a uniform cutoff linear in cooling budget, not in the ambient run length.

## Why an empty-slot segment cannot avoid an idle step too long

In a segment without input zero letters, the output can consume v remaining zero labels, so its state obeys
    s' = s-v,
    c' = (2/3)(c + 2^s - 2^s'),
provided the integer division is exact. Here s<=e and |c|<=2(2^e-1). A v=0,c=0 step is the idle self-loop. There are at most e steps with v>0 in an entire segment.

First consider c!=0 with a=v_2(c)<s. If the transition remains nonzero and still has a'<s', its gap a'-s' increases by at least one: for v=0 the exact v_2 rises by one; for v>0 and a<s' the added power difference has larger valuation, hence a'=a+1 and s'=s-v; otherwise the new carry is divisible by 2^(s'+1), entering the next regime. Thus after at most e such preliminary steps the state either has c=0 or satisfies v_2(c)>=s. Once in that latter regime it remains there whenever the carry is nonzero, since the sum in a transition is divisible by2^s' and the division by3 is odd. From c=0 any nonidle step consumes output labels, produces positive c, and enters this regime immediately.

Within the regime |c|>=2^s for c!=0. On a nonzero-to-nonzero step with v>0, the added amount 2^s−2^s' is smaller than |c|, so
    |c'| <= (4/3)|c|.
With v=0, exactly |c'|=(2/3)|c|. Since the added amounts are nonnegative, the carry can pass from negative through zero to positive at most once; once nonnegative it never becomes negative. At most two nonzero stretches need accounting (a possible nonidle entry from c=0 uses an output label). On each, initial magnitude <=2(2^e−1) and final nonzero magnitude >=1. If U counts all v=0 steps in these stretches, logarithmic accounting gives
    U log(3/2) <= 2 log(2(2^e−1)) + e log(4/3).
The right divided by log(3/2) is less than 4.13e+3.42 (or simply 4.14e+3.42). Adding at most e preliminary steps and at most e label-consuming steps shows the total count of nonidle steps is <7e+4. Thus every consecutive empty-input segment of length >=7e+5 has an idle step. Any longer segment can be shortened to that length, and any accepting segment at that length can be extended by idle loops, leaving the boundary states and final displacement unchanged.

A literal odd run includes at most one nonempty terminating zero slot in the reversed exponent read, hence cap 7e+6 is safe for literal run lengths. This also exceeds the strict ballot threshold 1+ceil(e/log_2(3/2)), so the previous no-drop preservation applies unchanged.

## Exact finite longest nonidle paths

One can sharpen the sufficient bound for a given e by enumerating reachable (r,s,c) states, then computing the longest path of empty-input nonidle transitions over (s,c), which is acyclic (either s decreases or nonzero |c| decreases). For e=1,...,12 my exact maximum nonidle length plus one among reachable states is
    1,2,3,3,3,7,10,12,15,17,19,24.
These are sharp **reachable-state idle thresholds**, not automatically the smallest possible clipping cutoff for accepted joins; some reachable states might lack an accepting continuation. They already give stronger certified finite run caps than the uniform linear formula at these levels.

Replay:
```js
function calc(e){
 let init=[e,e,0],K=t=>t.join(","),Q=[init],S=new Set([K(init)]);
 for(let k=0;k<Q.length;k++){
  let[r,s,c]=Q[k];
  for(let u=0;u<=r;u++)for(let v=0;v<=s;v++){
   let x=c+(1<<s)-(1<<(s-v))-(1<<r)+(1<<(r-u));
   if(x%3)continue;
   let t=[r-u,s-v,2*x/3],key=K(t);
   if(!S.has(key)){S.add(key);Q.push(t)}
  }
 }
 let mem=new Map;
 function L(s,c){
  let key=s+','+c;if(mem.has(key))return mem.get(key);let best=0;
  for(let v=0;v<=s;v++){
   if(!v&&!c)continue;let x=c+(1<<s)-(1<<(s-v));if(x%3)continue;
   best=Math.max(best,1+L(s-v,2*x/3));
  }
  mem.set(key,best);return best;
 }
 let max=0;for(let[r,s,c] of Q)max=Math.max(max,L(s,c));
 return max+1;
}
```

A candidate-block search with e cooling steps now has representatives of total word length O(e²) rather than the older O(e³), retaining the full signed displacement set. This compresses arbitrary initial odd runs without treating distinct actual starts as equal or claiming a bounded cooling budget on every trajectory.
