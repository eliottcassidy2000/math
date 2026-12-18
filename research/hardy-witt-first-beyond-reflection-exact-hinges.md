# The first Smith-reflection failure is an exact pair of hinges

Use the [two-center Ferrers formula](https://github.com/eliottcassidy2000/math/blob/fee339052fbbc9fa042a56011cb23cbd89db62ed/research/witt-two-center-hasse-smith-ferrers-formula.md). Write h=P u for the longer jet length, P=p^a its exact p-power factor, and v=v_p(c)>0 for the center depth. Let k be the shorter length. Let S_q denote the q-minor valuation minus q h v. The [reflection result](https://github.com/eliottcassidy2000/math/blob/c3a21198ec6583e2dcdbb7879d6e1245ef28bc84/research/ramanujan-witt-two-center-full-smith-reflection-and-sharp-threshold.md) identifies k=P+2 as the first possible failure. Its exact defect depends on how close the p-adic unit u is to ±1.

Put b_−=v_p(u−1), b_+=v_p(u+1), and
```
H_± = max(0, v − a − b_± + v_p(P+1)).
S_1 = −Pv − H_−,   S_(k−1) = −Pv − H_+.
```
The first/last Smith losses sum to 2hv+H_+−H_−. Full reflection holds precisely when H_+=H_−. For k≥4 the next pair has the opposite defect and every other pair reflects exactly. For k=3 the single middle loss differs from hv by H_−−H_+.

For p=2 and a≥1 the first extra slot reflects for every v≤a+1, and fails for every v≥a+2. At an odd prime a unit u not congruent to ±1 gives reflection at this extra slot for **every** depth. For p=2,a=0, the threshold is zero: one b is 1 and the other at least 2, so every positive depth breaks reflection at k=3.

## Proof

For q=1 or k−1 the shapes are single columns or single rows, of length j≤P+1. For 1≤j≤P the two Schur dimensions are binom(h,j) and binom(h+j−1,j), both of valuation a−v_p(j). All nonzero numerator contents below P have the valuation of their displacement, and the factorial removes exactly the orders 1 through j. Hence the best cost among j≤P is −Pv, attained at j=P. Adding one box contributes the valuation a+b_±−v_p(P+1) relative to the valuation zero at P, and gains area reward v. Taking the two minima proves the hinges. For 2≤q≤k−2, transposition still preserves the cost, so the central partial sums reflect; differencing gives the asserted compensation.

More generally whenever max(q,k−q)≤P the *normalized* minor valuation S_q depends only on (p,P,k,q,v), not on the unit u. Every allowed box has absolute content less than P, so its valuation is fixed, including center content zero of valuation a. Thus up through k=P+1 the entire normalized profile is unit-independent; at k=P+2 all partial sums other than the two outer unknowns are unit-independent. This is a local chart precision result, not a global Witt or shtuka gluing map.

## Exact edge replay

The loop computes valuations by binomial recurrences and compares both minima with the formulas.

```js

const vp=(n,p)=>{if(!n)return Infinity;let v=0;while(n%p===0){n/=p;v++;}return v;};
const minChecks=()=>{
let checks=0, witnesses={};
for(const p of [2,3,5,7,11,13])for(let a=0;a<=3;a++){
 const P=p**a,k=P+2;
 for(let u=1;u<=40;u++)if(u%p&&u*P>=k){
 const h=u*P;
 let lo=0,hi=0,Z=[0],Y=[0];
 for(let j=1;j<k;j++){lo+=vp(h+1-j,p)-vp(j,p);hi+=vp(h+j-1,p)-vp(j,p);Z.push(lo);Y.push(hi);}
 for(let v=1;v<=12;v++){
 const minus=Math.max(0,v-a-vp(u-1,p)+vp(P+1,p)),plus=Math.max(0,v-a-vp(u+1,p)+vp(P+1,p));
 let S=Math.min(...Z.map((q,i)=>q-v*i)),T=Math.min(...Y.map((q,i)=>q-v*i));
 if(S!==-P*v-minus||T!==-P*v-plus)throw Error(JSON.stringify({p,a,P,u,v,S,T,minus,plus}));
 checks++;
 }
 }
}
return checks;
};
if(minChecks()!==8676)throw Error("count");
```
