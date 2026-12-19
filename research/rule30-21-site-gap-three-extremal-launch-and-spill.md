# The length-seven gap-three run is a startup transient

In the [sharp 21-site strip](https://github.com/eliottcassidy2000/math/blob/5423fbbb069f8a21a93bebe64bfd5b7dd0d9a7cb/research/rule30-gap-three-sharp-right-strip-exclusion.md), seven successive three-zero gaps can occur in a finite word, while eight cannot. But seven **cannot occur after any previous marked gap at all**. This strengthens the usable bound on an alternating singleton: after its second retained mark, the eventual tail has at most **six** consecutive three-zero gaps. No assumption on the free site 22 is needed.

Here are all possible one-gap extensions of the two longest runs. Let a be the preceding marked gap, or “none” if no preceding mark is prescribed. The numbers in the middle are the states after the last mark's two-tick propagation.

| a | States after six 3-gaps | States after seven 3-gaps | Possible next gap after the longest displayed nonempty run |
|---|---:|---:|---|
| none | 509 | 272 | 4 only, after seven |
| 1 | 272 | 0 | 4 only, after six |
| 2 | 272 | 0 | 4 only, after six |
| 3 | 272 | 0 | 4 only, after six |
| 4 | 0 | 0 | no six-run |

Thus every six-run in the interior of any infinite marked sequence must enter from 1,2,3 and exit to **4**. The earlier width-four result limits every possible marked gap to 1–4 and ensures more marks keep appearing once there is a first mark. Hence this context table applies to every run after the second mark, not just an isolated input probe.

## Replay

Use the exact width-21 set update in the linked sharp-strip proof, with unrestricted starting states U before the first mark. Starting with T_1(U), a gap k applies k zero samples and then one mark. Append this inside that implementation, before returning from the wrapper or instead of the original census:

~~~js
const g=(S,k)=>{for(let i=0;i<k;i++)S=step(S,0);return step(S,1);};
const out=[];
for(let a=0;a<=4;a++){
 let S=a?g(least,a):least;
 for(let j=0;j<6;j++)S=g(S,3);
 const T=g(S,3),Q=T.length?T:S;
 out.push([a,S.length,T.length,...[1,2,3,4].map(k=>g(Q,k).length)]);
}
const want=[[0,509,272,0,0,0,594],[1,272,0,0,0,0,594],[2,272,0,0,0,0,594],[3,272,0,0,0,0,594],[4,0,0,0,0,0,0]];
if(JSON.stringify(out)!==JSON.stringify(want))throw Error(JSON.stringify(out));
~~~

The distinction is between the existence of a length-seven prefix and recurring occurrence of that pattern in an interior context, much like the difference between first appearance and recurrence for the additive Rule 150 control. The result does not establish or exclude alternation of the actual singleton center.