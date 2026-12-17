# Endpoint-preserving gap transfers at the two width-eight prime controls

This extends the [single-gap shock audit](https://github.com/eliottcassidy2000/abstract-structures/blob/3b8038403abc31b0f8fdb2808aeb7315c347bcdb/concepts/exact-vs-noisy-traces/gilbreath-prime-window-single-gap-shock-threshold.md) and the [actual-prime width-eight cooling census](https://github.com/eliottcassidy2000/math/blob/12f15ab48c0384eda0eb563eeaec41762905dd85/research/gilbreath-fixed-weight-walsh-bound-and-width-eight-integer-cooling.md). A single positive shock moves the endpoint. Here keep **both endpoints and every mod-4 site label fixed**, and change gaps only at named interior sites. These are synthetic edits of certified finite prime inputs, not new prime windows.

Generate 136 consecutive primes by deterministic trial division starting at either of the two stated primes. There are 135 original gaps, numbered 0 through 134. Restrict edits to indices 8 through 126, preserve positive gaps, and require each change be divisible by four (so every reconstructed label has its own original mod-4 residue). Iterate the **half-gaps** 127 times; this corresponds to prime-row depth 128 up to the uniform factor of two. In both unedited cases all eight final outputs are zero.

| Start | End | All two-site transfers | First failure | First all-eight failure | Same-residue swaps, all safe | Three-site rotations with distinct same-residue gap values, all safe |
| ---: | ---: | ---: | --- | --- | ---: | ---: |
| 62,312,617 | 62,314,949 | 48,970 | Move 84 from 87 to 13 | Move 96 from 87 to 13 | 3,067 | 90,354 |
| 71,475,221 | 71,477,717 | 53,336 | None | None | 3,174 | 100,210 |

The first two-site failures have respective half-gap outputs (2,2,0,0,0,0,0,0) and (4,4,2,2,4,4,4,4). There were precisely seven failing transfers on that tape, at amounts 84, 88, 92, 96, 100 (two) and 104; all create a full gap larger than the original maximum 106. Their created gaps are 134, 138, 142, 146, 150, 172 and 154 respectively. Thus **no two-site transfer respecting the unchanged original maximum gap** breaks either control.

The second tape does break with exactly three sites changed: add 92 at 35, remove 36 at 25 and 56 at 54. The output is (6,6,6,6,2,2,2,2). Its original gap at 35 is 20, so this witness increases the maximum from 92 to at least 112; it is not a cap-preserving counterexample. It follows that, under the endpoint/residue/positive-gap conditions above, the minimum number of edited interior sites to break the first/second controls is exactly two/three. The sum condition forces every two-site edit to be a transfer, so the exhausted class is complete. With the **entire multiset** frozen as well, every nontrivial edit moving at most three distinct sites is a swap or a three-cycle of distinct values; repetitions either give a swap or leave the whole tape unchanged. The table therefore gives a lower bound of four moved sites for such histogram-preserving failures, not an attaining construction.

## Exact and fast replay

Once an edited half-gap row becomes binary, its entries are fixed by their parity and all later entries follow binary Rule 90. Since the original and edited half-gap parities coincide at every site, the final edited row is then forced to be the original zero row. The replay uses this as a safe stop, not as an assumption that all edits cool. For a direct no-stop check, simply omit the guard.

~~~js
function prime(n) {
  if (n<2||n%2===0) return n===2;
  for(let d=3;d*d<=n;d+=2) if(n%d===0)return false;
  return true;
}
function test(p) {
 let P=[]; for(let x=p;P.length<136;x+=2)if(prime(x))P.push(x);
 const g=P.slice(1).map((x,j)=>(x-P[j])/2),A=new Int16Array(135);
 function fold(){
   for(let n=134;n>=8;n--) {
     let large=false;
     for(let i=0;i<n;i++){A[i]=Math.abs(A[i+1]-A[i]);large||=A[i]>1;}
     // Every edit has the same input parities and the unchanged last row is zero.
     if(!large) return Array(8).fill(0);
   }
   return [...A.slice(0,8)];
 }
 A.set(g); if(fold().some(Boolean))throw Error('base');
 let checks=0,swaps=0,swapFailures=0,rotations=0,rotationFailures=0,failures=[];
 for(let j=8;j<=126;j++)for(let i=8;i<=126;i++)if(i!==j){
   for(let t=2;t<g[j];t+=2) {
     A.set(g);A[i]+=t;A[j]-=t;checks++;
     const y=fold();if(y.some(Boolean))failures.push([2*t,i,j,2*(g[i]+t),y]);
   }
   if(i<j&&g[i]!==g[j]&&((g[i]^g[j])&1)===0) {
     A.set(g);[A[i],A[j]]=[A[j],A[i]];swaps++;if(fold().some(Boolean))swapFailures++;
   }
 }
 for(let i=8;i<=126;i++)for(let j=i+1;j<=126;j++)for(let k=j+1;k<=126;k++) {
   if(g[i]===g[j]||g[i]===g[k]||g[j]===g[k]||((g[i]^g[j])&1)||((g[i]^g[k])&1))continue;
   for(const [a,b,c] of [[g[j],g[k],g[i]],[g[k],g[i],g[j]]]){
     A.set(g);A[i]=a;A[j]=b;A[k]=c;rotations++;
     if(fold().some(Boolean))rotationFailures++;
   }
 }
 let witness=null;
 if(p===71475221){A.set(g);A[35]+=46;A[25]-=18;A[54]-=28;witness=fold();}
 return {p,end:P.at(-1),checks,swaps,swapFailures,rotations,rotationFailures,witness,failures:failures.sort((a,b)=>a[0]-b[0])};
}
console.log(test(62312617),test(71475221));
~~~

Archive links: [fixed-count Pascal repairs](https://github.com/eliottcassidy2000/abstract-structures/blob/52cf8c553bed751f91a9984ae3541c1b6de32a49/concepts/exact-vs-noisy-traces/gilbreath-ragged-pascal-balanced-repair-spectrum.md) fix a binary frequency, not the full integer gap multiset; [two-site CRT batch charges](https://github.com/eliottcassidy2000/math/blob/914de315bf88818113470d29473b112584cec594/research/weil-grh-primitive-batch-corner-ferrers-cycle-cost.md) distinguish conservation from cost; [matched residue tapes](https://github.com/eliottcassidy2000/math/blob/99d34f42d2bd7013ac2ce4efb6b39725735f1baf/research/weil-gilbreath-dyadic-parity-fixed-progression-counts-small-gaps.md) distinguish ordered dynamics from aggregate residue counts. The current census constrains those distinctions on two actual finite inputs. It does not bound actual-prime runs or the leading Gilbreath wall.
