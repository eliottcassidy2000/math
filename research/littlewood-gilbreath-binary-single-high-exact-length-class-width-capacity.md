# Binary single-high interval observers: exact width capacity and whole-length-class optimization

This extends [Euler's all-distance physical endpoint result](https://github.com/eliottcassidy2000/math/blob/e47ac7bf857228c35d596f023df3e938561147bf/research/euler-gilbreath-binary-single-high-neutral-ground-doubles.md) and [Neményi's clean width budget](https://github.com/eliottcassidy2000/math/blob/2ac2564ce42f18098766677b3c5d0bfc09311070/research/nemenyi-gilbreath-coarse-binary-single-high-full-width-budget.md). We ask which distances are physically possible under a width cap, then solve the exact optimization if probes are bought in whole length classes. This is the latent single-high register (with arbitrary target colors), not actual-prime apex necessity.

## Every translation-complete length menu has an adjacent-only distance law

K candidate slots lie in physical order. A query [u,v) returns whether the exceptional slot lies inside; prefix marks range from 0 to K. Trust the exact total, so 0,K are fused, but distinct complementary intervals are distinct physical queries. Let c_l≥0 be the nonnegative weight/multiplicity of every interval of length l (same for all starting positions). Drop l=K, whose report is constant. Put C_j=Σ_(l≤j)c_l.

For a nonconstant target color word, define its interior transition set D={1≤b≤K−1: colors of slots b−1,b differ}. Then the least weighted report distance over different-colored slots is exactly

    min_(b∈D) [C_b+C_(K−b)].

**Proof.** Two candidates i<j disagree on paid reports crossing the contiguous prefix set S={i+1,...,j}. There is at least one b∈D in S. For each length l≤b there is a left-crossing interval of length l: between outside marks 0..i and inside marks i+1..j, the available distances fill every integer 1..j, hence include l≤b≤j. Likewise for each l≤K−b a right-crossing interval exists, since inside marks i+1..j and outside j+1..K realize all distances 1..K−i−1, including K−b. These two crossings are distinct physical intervals even if endpoints fuse. Thus the distance is at least C_b+C_(K−b). Conversely the adjacent pair at each transition b differs precisely on intervals incident to b, of total weight C_b+C_(K−b). This proof works for any number of target colors and any length menu, including no adjacent reads. It does not say adjacent transitions suffice for arbitrary sparse selected individual intervals.

For all physical intervals of length≤w, c_l=1 for l≤w. Write m=min_(b∈D)min(b,K−b); the sum min(w,b)+min(w,K−b) is nondecreasing as min(b,K−b) increases. Hence the maximum feasible distance with this width constraint is **min(w,m)+min(w,K−m)**. The minimum possible width at distance d≤K, ignoring the count, is

    w*=ceil(d/2)       if d≤2m,
    w*=d−m             if d>2m.

Thus even when only one target bit matters, a transition near the physical endpoint forces a larger width. For 000111000111 versus 001100001111 (same populations and number of cyclic changes), m=3 versus2; at distance 7, widths 4 versus5 are necessary and sufficient. Buying all intervals at that width attains them; their minimum individual-bank counts can differ.

## Whole length classes: exact joint cost/width optimization

Let c_l∈{0,1}, with each chosen length l buying ALL K+1−l distinct physical intervals, up to a maximum allowed width w. Fix the number T of chosen classes. Pair l=i and K−i, 1≤i≤floor((K−1)/2), call their choices x_i,y_i. The required transition distances depend only on D'={min(b,K−b): b∈D}. At m∈D' the distance is

    T + Σ_(i<m)(x_i−y_i)+x_m.

For even K the middle class x_(K/2) is unpaired (y=0), and this same identity holds. Track two counters t=number chosen so far and b=balance of short vs long choices. On processing pair i choose x,y∈{0,1} allowed by w, check T+b+x≥d if i∈D', then update (t,b)→(t+x+y,b+x−y). Charge (K+1−i)x+(i+1)y. Start at (0,0), retain the minimum charge at each state, require final t=T; minimize over T. This is a finite exact dynamic program (O(K^4) arithmetic steps if all T are tried). The identity proves necessity AND sufficiency since every possible class choice is represented. It is a different model from the optimal arbitrary sparse individual bank.

For K=12 the no-width-cap costs at distances d=1..12:
    000111000111 : 7,10,17,21,28,32,40,44,52,57,66,72
    001100001111 : 5,11,16,22,28,34,40,46,53,60,67,75
For the first word d=7 is attained by whole lengths 1,2,3,6; for the second word d=7 by 1,2,4,8,10. These minimize count of full classes but do not minimize physical width simultaneously; adding the width constraint to the DP gives that tradeoff.

## Replay: 5,318 exact DP vs complete class searches

```js
function best(K,D,d,max=K-1){let best=Infinity;
 for(let T=0;T<=max;T++){let map=new Map([["0,0",0]]);
 for(let i=1;i<=Math.floor(K/2);i++){let nxt=new Map,mid=2*i===K;
 for(let [key,ob]of map){let [t,b]=key.split(",").map(Number);
 for(let x=0;x<=1;x++)for(let y=0;y<=(mid?0:1);y++){
 if((x&&i>max)||(y&&K-i>max)||t+x+y>T||(D.has(i)&&T+b+x<d))continue;
 let z=[t+x+y,b+x-y].join(","),c=ob+(K+1-i)*x+(i+1)*y;
 if(!nxt.has(z)||nxt.get(z)>c)nxt.set(z,c);
 }}map=nxt}
 for(let [key,c]of map)if(+key.split(",")[0]===T)best=Math.min(best,c)}
 return best;
}
let checked=0;
for(let K=2;K<=10;K++)for(let m=1;m<1<<Math.floor(K/2);m++){
 let D=new Set(Array.from({length:Math.floor(K/2)},(_,i)=>i+1).filter(i=>m>>(i-1)&1));
 for(let w=1;w<K;w++){let brute=Array(K+1).fill(Infinity);
 for(let mask=0;mask<1<<w;mask++){let C=[0],c=0;
 for(let j=1;j<K;j++){let x=mask>>(j-1)&1;C.push(C[j-1]+x);c+=(K+1-j)*x}
 let d=Math.min(...[...D].map(i=>C[i]+C[K-i]));for(let j=1;j<=d;j++)brute[j]=Math.min(brute[j],c)}
 for(let d=1;d<=K;d++){if(best(K,D,d,w)!==brute[d])throw Error([K,m,w,d]);checked++}
 }}
if(checked!==5318)throw Error("count");
```

## Three archive connections
- [May S15 quotient transport and good-cut gas](https://github.com/eliottcassidy2000/math/blob/96ee440e0c4f16c686ef1c496ef11cc9b5941e4c/07-reflections/quotient-transport-and-good-cut-gas.md) treats chosen intervals as the raw physical cut carrier; here a whole length class makes all crossing distances available because each starts at every legal position.
- [Chord staircase first-layer Hamilton spectrum](https://github.com/eliottcassidy2000/math/blob/96ee440e0c4f16c686ef1c496ef11cc9b5941e4c/research/cauchy-chord-first-layer-hamilton-spectrum-rigidity.md) records the literal separation coefficients before folding by mirror. Here symmetric lengths i and K−i require separate physical costs even though the transition radius can be folded.
- [Polygonal Pascal hexagon clocks](https://github.com/eliottcassidy2000/math/blob/96ee440e0c4f16c686ef1c496ef11cc9b5941e4c/05-knowledge/results/polygonal_pascal_hexagon_clocks_20261205/README.md) distinguishes the available pair interactions from a scalar growth count; the paid width and degree in this observer are distinct parameters, exactly as in the polygonal versus simplex axes.

Next: minimal sparse physical banks under simultaneous distance and width, not just whole-class purchase, and actual-prime conditional or unconditional realization.
