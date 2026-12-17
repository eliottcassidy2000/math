# The twenty-odd bridge crossover at 54 is permanent

The [synchronized twenty-odd Pell bridge law](https://github.com/eliottcassidy2000/math/blob/bfbbfa38365d58d424b0c05eb37b582f9998cea6/research/collatz-twenty-odd-pell-shared-drop-clock-and-survival-crossover.md) computed the sign through step 1027. Here is an all-time certificate: **the three-halving bridge has a strictly greater relative survivor fraction at every finite step t≥54**. The opposite strict inequality holds for steps 32–53, and they tie up to step 31. This is for the *two particular post-bridge cylinders*, not the entire unconditioned twenty-odd families. The analogous [full fourteen-odd calculation](https://github.com/eliottcassidy2000/math/blob/fb40a3464565c94738af6c83352cc83775fb965f/research/collatz-fourteen-odd-pell-exact-drop-law-single-crossover.md) suggested comparing the whole survivor distribution rather than extending the time scan.

## A finite one-crossing certificate

At time 27 the difference, scaled by 4, between the odd-count distributions is +1,−2,+1 at accumulated counts 20,21,22. Use the shared free parity continuation; write D_t(k) for the signed live count. Its unnormalized update is Pascal addition followed by the height gate:
```
D_(t+1)(k) = [3^k > 2^(t+1)] · (D_t(k) + D_t(k−1)).
```
The exact distribution at 54 has negative entries precisely at 35,36,37, positive entries at 38 through 49, and total 279949. Therefore every upper tail is nonnegative and the total is strictly positive. To propagate forever, pad the states with an absorbing first-drop state below all live counts. At a fixed later time, the probability of survival under a shared suffix is a nondecreasing function f(k) of the time-54 count, by the height gate. At the lowest live count 35 it is strictly positive: an all-odd suffix survives. Discrete summation by parts expresses the signed expectation of f as f(35) times the positive total plus the nonnegative upper tails weighted by successive increments of f. It is therefore strictly positive. The omitted carry affects only finitely many marked exponents at each fixed time, as in the source. No claim about uniformity in time on each individual index, or about Collatz generally, follows.

```js
let D=Array(23).fill(0n);D[20]=1n;D[21]=-2n;D[22]=1n;
for(let t=27;t<=54;t++){
 if(t!==27)D=Array.from({length:D.length+1},(_,k)=>
   3n**BigInt(k)>2n**BigInt(t)?(D[k]??0n)+(D[k-1]??0n):0n);
 const S=D.reduce((a,b)=>a+b,0n);
 if(t<=31?S!==0n:t<=53?S>=0n:S!==279949n)throw Error('total at '+t);
}
const sign=D.flatMap((v,i)=>v===0n?[]:[(v>0n?'+':'-')+i]);
if(sign.join()!==['-35','-36','-37',...Array.from({length:12},(_,i)=>'+'+(38+i))].join())throw Error('ordered tails');
```
