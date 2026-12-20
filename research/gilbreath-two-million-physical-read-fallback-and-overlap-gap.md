# Availability of the actual two-million-gap raw-read fallback

[Shannon's row-161 selector](https://github.com/eliottcassidy2000/math/blob/5e18c1ea79ebda2cacf39e6e9e211b0694a3028d/research/shannon-gilbreath-two-million-exact-six-pair-omission-graph.md) reduces raw-magnitude ambiguity to six pairs on nine named sites, with the ten base prime tests intact. Here availability of an exact raw read is revealed **before** building a bank. The selected reads must be a vertex cover using only available vertices. This is separate from [one erasure during the raw reads](https://github.com/eliottcassidy2000/math/blob/d4812e1c4223b01fab6b02c60827675d909d09d9/research/euler-gilbreath-two-million-adaptive-physical-erasure.md), [an erased added divisibility test](https://github.com/eliottcassidy2000/math/blob/4da21bdb854706ef40599fdcb1b0b0ee241d52f6/research/euler-gilbreath-two-million-one-erased-extra-prime.md), or [replacement of the panel](https://github.com/eliottcassidy2000/math/blob/762d07692d927e1f94edba36970557ce82f6e67e/research/hadamard-gilbreath-two-million-row161-optimal-replacement-panels.md).

## Four reads, five reads, or no raw bank

The graph has two detached pairs and tree edges c–l, c–l', c–b, b–f. The center c is 1319942, the bridge b is 1319945, and the far leaf f is 1319944. Each outside pair needs one available endpoint.

* If the center is available, choose it and an available end of b–f for a four-read bank. If both ends of b–f are unavailable, no bank works. Every two-read tree cover contains c: without c, all three of its neighbors are compulsory.
* If c is unavailable, all three neighbors l,l',b must be available. They cover the entire tree, giving an exact five-read fallback. If any is unavailable, no bank works under this base panel.

Weight an available active site by z. The exact availability polynomials for the two mutually exclusive minimum budgets are
\[
A_4(z)=z(2z+z^2)^3(1+z)^2,\qquad
A_5(z)=z^3(2z+z^2)^2(1+z).
\]
For a uniform quota of r available sites out of N, extract degree r after multiplying by (1+z)^(N−9) and divide by binom(N,r). Under independent availability p the probabilities are \(p(2p-p^2)^3\) and \((1-p)p^3(2p-p^2)^2\). At p=1/2 the probabilities of four reads, five reads, and no raw bank are **54/256, 9/256, 193/256**. Conditional on a raw bank existing, it fits four reads with probability 6/7.

If availability itself must be probed, distinguishing the three outcomes takes **eight yes/no status queries** in the worst case. Inspect the center, then conditionally the b–f pair or all three neighbors, plus the two outside pairs. For necessity an adversary makes c unavailable and its three neighbors available, and in each detached pair returns unavailable at the first probe and available at the second. Until those eight positions have been inspected, a completion changes the outcome. The exact recursion below also gives minimum mean status cost **483/128** for independent fair masks: either c or b can be queried first at that mean optimum. These are status queries, not reads of the half-gap values.

## Comparison to the worst graph with the same overlap count

The actual graph has six pairs on nine active sites, so it reuses three endpoints in [Gauss's accounting](https://github.com/eliottcassidy2000/math/blob/9da5f278749c1635c4e2b9f9748a3cd48d4bf868/research/gauss-selector-sharp-two-incidence-overlap-penalty.md). A triangle plus three disjoint pairs has the same counts, and is worst there for the probability of having an omitted full pair. On the nine active sites the difference in independent-set polynomials is
\[
I_{\rm actual}(z)-(1+3z)(1+2z)^3=2z^3(1+2z)^2.
\]
For a fixed quota of r *omitted* reads, the actual fixture is safer by the coefficient of \(2z^3(1+2z)^2(1+z)^{N-9}\), divided by binom(N,r). The difference starts at three omissions. This comparison uses the verified six raw supports, not a synthetic replacement.

## Replay

```js
const audit = ()=>{
const V=9,E=[[0,1],[2,3],[4,5],[4,6],[4,7],[7,8]];
const sized=Array(1<<V).fill(99),hist=Array.from({length:10},()=>[0,0,0]);
function pop(m){let r=0;while(m){m&=m-1;r++;}return r;}
for(let i=0;i<sized.length;i++)if(E.every(([a,b])=>(i>>a&1)||(i>>b&1)))sized[i]=pop(i);
const T=sized.map((_,m)=>{
 let b=99;for(let z=m;;z=(z-1)&m){b=Math.min(b,sized[z]);if(z===0)break;}
 hist[pop(m)][b===4?0:b===5?1:2]++;
 return b;
});
const memo=new Map();
function rec(mask,ones){
const key=(mask<<V)|ones;if(memo.has(key))return memo.get(key);let a=[];for(let j=0;j<1<<V;j++)if((j&mask)===ones)a.push(j);
if(a.every(x=>T[x]===T[a[0]]))return [0,0];
let cap=99,avg=99;for(let i=0;i<V;i++)if(!(mask>>i&1)){
 const x=rec(mask|1<<i,ones),y=rec(mask|1<<i,ones|1<<i);cap=Math.min(cap,1+Math.max(x[0],y[0]));avg=Math.min(avg,1+(x[1]+y[1])/2);
}const z=[cap,avg];memo.set(key,z);return z;
}
return {hist,optimal:rec(0,0),roots:Array.from({length:V},(_,i)=>{const a=rec(1<<i,0),b=rec(1<<i,1<<i);return [i,1+Math.max(a[0],b[0]),1+(a[1]+b[1])/2];})};
};
const a=audit();
if(String(a.hist.map(r=>r[0]))!=='0,0,0,0,8,28,38,25,8,1' || String(a.hist.map(r=>r[1]))!=='0,0,0,0,0,4,8,5,1,0' || String(a.optimal)!=='8,3.7734375')throw Error(JSON.stringify(a));
```

Archive draws: [Fermat's endpoint split](https://github.com/eliottcassidy2000/math/commit/2f073e89892a79e49999a740a952705cd82647ae) preserves named capacity, [rooted quartic read banks](https://github.com/eliottcassidy2000/math/commit/e0aed462816c25132a6679b21765f5a0ff3c69ae) distinguish a physical query count from abstract distance, and [fourth-trace cut codes](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) turn an incidence model into a concrete reading bank. This is for the final-prefix fixture with the named ten-test wheel, not an infinite result.
