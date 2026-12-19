# The eight-row raw menu cannot tolerate two lost bits or one wrong bit

The [seven-bit optimum](https://github.com/eliottcassidy2000/math/blob/6ec814f321f8acb111381fd789c53c60f0554dd7/research/gilbreath-eight-row-seven-color-bits-global-menu-minimum.md) tolerates one flagged color erasure alongside one missing prime check. In the very same eight-row startup model, **distance three is impossible even if every available raw coordinate in rows 9–13 is supplied once**. A single bad history disagrees only in the two nonparity bits at (append,depth)=(29,13), and passes four of the five primality checks. Erasing those two physical reads hides it. Alternatively a one-bit error can move both the actual and bad report vectors to the same midpoint. The obstruction is in the append-84 verifier, not necessarily after a full measured suffix.

The exact scan with the full raw bank and discrepancy budget two returns no bad state for a missing prime site 8, 16, or 17; with site 14 or 19 missing it returns six bad final states, all with the displayed same discrepancy mask. For the lower bound only one such state is needed. The count here is the number of retained final states, not the number of paths.

This also gives an exact statement in the **reread-allowed** model: every distance-three bank must repeat at least one of those two coordinates (or use a new kind of observation outside the menu). This differs from the [XOR-report model](https://github.com/eliottcassidy2000/math/blob/965ca1560504fdd1fa5cf1fab4ff39285d245801/research/euler-gilbreath-four-read-balanced-distance-packets.md), in which several reports may reuse the same physical observations and a report, not the physical value, is corrupted.

Replay: use the recent seven-bit global-menu code through the definitions of find and pop, then run:
~~~js
const all=(1n<<BigInt(menu.length))-1n;
const want=menu.reduce((s,[n,j],i)=>n===29&&j===13?s|(1n<<BigInt(i)):s,0n);
const counts=sites.map(d=>{
 const bad=find(d,all,2);
 if(bad.some(x=>x!==want))throw Error("different mask");
 return bad.length;
});
if(String(counts)!=="0,6,0,0,6")throw Error("distance check");
~~~
Sources, supplied baseline colors and the nonerased prime results are held exact throughout. This is an information limit for a finite Gilbreath observer, not an infinite prime-gap statement.