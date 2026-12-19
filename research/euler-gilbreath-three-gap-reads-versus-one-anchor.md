# One prime anchor replaces three compulsory gap reads in the fixed Gilbreath observer

For the [prime-11 twelve-level observer](https://github.com/eliottcassidy2000/math/blob/2fa26cf3dc5bba8e3433977f67f8cbd0ae784339/research/euler-gilbreath-prime-11-twelve-level-anchor.md), restrict the added read type to exact single half-gaps, with the same background cap and supplied mod-8 colors. Then exactly **three** additional reads are necessary and sufficient. The unique three-read bank is indices 0, 1, 2 (zero-based). A single prefix-total read at prime 11 certifies all three, because their sum saturates the sum of their lower endpoints.

For necessity, the first wall checked uses only source cells 0 and 1; its forward domain depends on no other read. With either cell left unread, a value above one survives. The replay checks this by reading the other two of the first three cells; any other read cannot affect that first wall, and using no more information only enlarges its domain. Thus every gap-only certificate must pin indices 0 and 1. The second wall depends only on source indices 0, 1, 2, and with just 0,1 pinned it still fails. Therefore 2 is compulsory as well. Those three reads reproduce the post-anchor initial domains exactly, giving the certified binary reset at row 64.

In the prime-23 replay, replace its final checks by:
~~~js
function exactGaps(bank){
 const x=S[0].slice();
 for(const i of bank) x[i]=1<<(a[i]>>3);
 return run(12,x);
}
if(exactGaps([0,1,2]).reset!==64||exactGaps([0,1]).bad!==2||
   exactGaps([0,2]).bad!==1||exactGaps([1,2]).bad!==1)throw Error("gap budget");
~~~

This is a minimum for the fixed forward observer, not an information lower bound over arbitrary proof methods using exact single gaps. The argument identifies the precise advantage of the anchor channel in that observer: one measured sum pins three named coordinates by positivity.