# The Lucas pulse test without interval rereads, at every length

This closes the physical no-reread boundary in [Euler's circular run theorem](https://github.com/eliottcassidy2000/math/blob/490b7fe1523a7856145cade31ed56052ee273e88/research/euler-gilbreath-lucas-pulse-circular-run-depth.md) and extends [Hadamard's trusted dyadic exception](https://github.com/eliottcassidy2000/math/blob/3662954d835ec6fe437849e7c893fa2bc907cf1b/research/hadamard-gilbreath-binary-apex-adaptive-cycle-lucas-exact-dyadic-lower.md). This is the **specified inconsistent first transcript**, not an all-transcript adaptive theorem or a prime realization.

Let L≥3, with all adjacent gap reports equal to c and reported or known total Lc+1. There is at most one lie; the mismatch means it is already spent. With trusted span there are exactly L candidates, a single +1 pulse in one of the L gaps. Without trusted span there is also a uniform candidate (the total read was the lie), at the join of the two ends of the cyclic candidate order. All adjacent singleton reads and the full interval are unavailable for further queries. Every other interval is allowed once. The task is only to distinguish zero from positive apex.

Write s=popcount(L−1)−v₂(L), u=2^s. The exact number of **additional** reads is
```
                                  no trusted span     trusted span
L is a power of two                     2                   0
L is one less than a power of two       s+1                 s+1
all other L                             s+1                 s
```

## No trusted span: pad only the final singleton

The pulse is positive iff its position j (zero-based) is a submask of L−1, by Lucas and the fact that binary absolute differences equal XOR. There are u positive runs in the pulse list: the v₂(L) trailing ones of L−1 expand each upper submask into a whole run. The two ends are positive; the extra uniform candidate separates the ends by one negative run. There are exactly 2u runs on the candidate circle.

For u≥2, Euler's transition bound gives depth at least s+1. For the upper bound bisect the number of **entire runs** while at least four runs remain. Each half contains at least two original candidate positions, so the circular split is physical: choose the side not containing the uniform candidate as the actual interval (or take its complement). Each branch is a contiguous block of original runs. At the last node the block has two runs. If both have two or more positions, take their split. If one is a singleton, include one previously discarded adjacent position on its outside end. This is possible because a two-run final block sits inside an original circle of at least four runs. Both sides then still contain at least two original positions, and the padding affects no surviving candidate. Selecting the side excluding the uniform candidate again gives a legal physical interval. An interval that splits the surviving candidates cannot have been previously asked, since the lie is already spent. This proves the upper bound without physical rereads.

If u=1 all pulses are positive and only the uniform tape is zero. A single query separating it would have to be the already used full interval. The two length-(L−1) intervals together cover the pulse positions, and the OR of their responses decides. This case is exactly L a power of two.

## Trusted span: the central run controls the exceptional read

Now the L pulses form a line of 2u−1 alternating runs, with positive runs at both ends. If u=1 the target is constant. Otherwise the transition bound is s, since there are 2u−2 transitions and a binary interval split loses at most two in total.

If the **central run** has at least two positions, depth s is attainable. For u≥4, select the middle u−1 whole runs, leaving u/2 original runs of the current list on each side. The selected child's central run is exactly the parent central run. In the other child, the two equal-colored runs next to the removed middle merge and become the new central run, which also has at least two positions. Both children have u−1 runs. Continue down to three runs, then test the central run. Every selected interval contains at least two surviving candidate positions and excludes the nonempty end runs on both sides, so it is neither a singleton nor the whole physical interval. If a run has holes of already discarded candidates, include those holes in its interval; they cannot change the answer class.

The central run is the gap between the lower and upper halves of the submask list. Write L−1=2^a+b, with 0≤b<2^a. Its length is 2^a−b−1. For u≥2 this is positive, and equals one exactly when L=2^(a+1)−1. Thus every remaining length except a Mersenne length has the required long center.

At a Mersenne length the whole pulse line strictly alternates. Equality in the transition bound at depth s forces a perfect tree, losing two transitions at every query. Follow the internal interval child each time. It is an alternating block of consecutive original candidates; the last such block has three, A–B–A. Isolating B would need its singleton interval, already read. This is Hadamard's obstruction. The no-trusted-span algorithm supplies the matching s+1 upper bound (its decisions may simply be restricted to pulses). No lower bound here is being claimed for unrestricted first-query strategies.

## Independent small minimax

Enumerate only physically available intervals of lengths 2 through L−1. A split on the surviving candidates cannot repeat an earlier informative query, so no extra used-set register is needed. The replay checks both trust settings for L=3,…,20.
```js
const checked=(()=>{function test(L,trust){
 const n=L-1,K=L+(!trust),ALL=(1<<K)-1,X=[];let P=0;
 for(let j=0;j<L;j++)if((j&n)===j)P|=1<<j;
 for(let a=0;a<L;a++)for(let b=a+2;b<=L;b++)if(b-a<L)X.push(((1<<b)-1)^((1<<a)-1));
 const m=new Map;
 function C(S,r){if(!(S&P)||!(S&~P))return true;if(!r)return false;let key=S*16+r;if(m.has(key))return m.get(key);let ok=false;
 for(const Q of X){let A=S&Q;if(A&&A!==S&&C(A,r-1)&&C(S^A,r-1)){ok=true;break}}m.set(key,ok);return ok}
 let z=0;while(!C(ALL,z))z++;
 let s=0,t=0;for(let v=n;v;v&=v-1)s++;for(let v=L;v%2===0;v/=2)t++;s-=t;
 let a=trust?s+(((L+1)&L)===0?1:0):s?1+s:2;
 if(z!==a)throw Error(JSON.stringify({L,trust,a,z}));return z;}
let N=0;for(let L=3;L<=20;L++)for(const trust of [false,true]){test(L,trust);N++;}return N;})();
if(checked!==36)throw Error(checked);
console.log(checked);
```

Archive transfers: [guarded Zeckendorf chord edits](https://github.com/eliottcassidy2000/math/commit/fff9930459e1c9ab223e63611e0635954f6c2209) suggest padding the final singleton with an already excluded address; [the primitive triples behind Moore’s cycle exception](https://github.com/eliottcassidy2000/math/commit/a64a29a233980143ca5df41acf65363abf03d3f0) suggest separating the circular and linear continuation rules before counting rungs; [ramified Frobenius comparison depth](https://github.com/eliottcassidy2000/math/commit/7b8787b0eae60110eb4879d02ce655249e1165bd) suggests keeping the one exact grade where an otherwise unchanged comparison fails. The statements here concern literal intervals in the pulse fiber.
