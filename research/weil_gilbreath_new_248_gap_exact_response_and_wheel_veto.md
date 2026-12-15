# The new 248-gap frontier: exact response ranges and a frozen-fragment wheel veto

Use the [fifteen-million-prime cap frontier](https://github.com/eliottcassidy2000/each-problem/blob/bef19b06b037dcb8557b59915c38b56eb475a64d/gilbreath/packed-wall-fifteen-million-primes-cap-frontier.md). Reconstruct its seven named cones by trial division in a local interval, and replace only the gap from 191,912,783 to 191,913,031 by a positive even G. All other gaps are frozen. Only G=248 in this experiment is known to be the original consecutive-prime window.

| Depth | Endpoint | Target cap | True apex | All even G passing |
|---:|---:|---:|---:|---|
| 169 | 191,913,031 | 8 | 60 | 2 through 196 |
| 172 | 191,913,031 | 4 | 58 | 2 through 194 |
| 203 | 191,913,031 | 4 | 24 | 2 through 228 |
| 216 | 191,913,031 | 4 | 8 | 2 through 244 |
| 225 | 191,913,563 | 8 | 10 | 2 through 244, or 266 through 282 |
| 229 | 191,913,871 | 6 | 8 | 2 through 240 |
| 234 | 191,913,641 | 4 | 6 | 2 through 244, or 266 through 282 |

Thus the seven marked tests pass together exactly at even gaps 2 through 194. Unlike the individual threshold verdicts on the [earlier frozen 180-gap ray](https://github.com/eliottcassidy2000/math/blob/0909cab62dc88525b37fa6742b68c215d172cec2/research/ramanujan_gilbreath_first_breakers_full_single_gap_response_20261215.md), the two late tests have a second disconnected safe band.

## Exact tail and arithmetic veto

In the first four cones G is an extreme source. Only its boundary descendant sees it. Fold the unchanged prefix alone and record its rightmost values, then apply the corresponding absolute subtractions to G. Those toll sums are 188,190,224,240. Above their sum the respective apices are exactly G minus that sum. This is a slope-one extreme response, in contrast to an interior source can have slope zero.

For the remaining three cones propagate affine formulas aG+b on a certified right tail, raising its cutoff whenever an absolute difference may change sign. Start with slopes zero except at the marked gap, where the slope is one. At every step the resulting tail slopes are again zero or one; the cutoff ensures the sign used is valid. The last three certified cutoffs are 274,256,278, and their formulas are G−274, 8, G−278 respectively. The finite scan through 560 and these symbolic tails exhaust all positive even replacements.

Changing only this gap translates the *49* original prime labels from 191,913,031 through 191,913,871 by G−248. Their residues contain every nonzero class modulo each prime 2,3,5,7,11,13,17. Consequently if all these translated labels are still prime then **G≡248 mod 510,510**: a shift nonzero modulo one of these primes forces a composite in that fragment, and the translated labels are always much larger than 17 for positive G. No cap-repair value is in this class. In fact every hypothetical other positive admissible value is at least 510,758, and breaks the depth-172 cap since that apex is already G−190. This is only a necessary condition for fixed-fragment primality; it does not assert a prime-preserving larger shift or rule out changing the surrounding gaps.

[The two-endpoint pulse clock](https://github.com/eliottcassidy2000/math/blob/62da31dafd615c5702e562d2158dd6e65ad6e565/research/gilbreath-three-pulse-two-endpoint-clock-rule90.md) compresses binary equal-height tolls; the exact trial here keeps unequal tolls. [The four-fold spacing law](https://github.com/eliottcassidy2000/abstract-structures/blob/0a385853008e667b96c7e5ee75ea4c2097c7b6fd/abstract-concepts/gilbreath-four-fold-two-pulse-spacing.md) likewise has disconnected safe bands in a synthetic model, not a replacement proof for this background. [The prior prime-wheel obstruction](https://github.com/eliottcassidy2000/math/blob/3bdb4e26171017b45d65e4bec8f2cb6b1220171f/research/gilbreath_shared_depth161_gap_exact_saturation_and_prime_wheel_20261215.md) transfers directly once the actual marked fragment is checked. None provides the infinite cap or the global prime-gap and parity-run benchmarks.

## Replay

```js
const data=(function(){
const L=191904001,U=191914001,p=[];
for(let x=L;x<=U;x+=2){let d=3;while(d*d<=x&&x%d!==0)d+=2;if(d*d>x)p.push(x);}
const v=191913031,J=p.indexOf(v);
if(p[J-1]!==191912783)throw Error('not consecutive'); 
const tests=[[169,v,8],[172,v,4],[203,v,4],[216,v,4],[225,191913563,8],[229,191913871,6],[234,191913641,4]];
function fold(A,d){for(let i=0;i<d;i++){for(let j=0;j+1<A.length;j++)A[j]=Math.abs(A[j+1]-A[j]);A.pop();}return A[0];}
const inputs=tests.map(([d,last,cap])=>{let j=p.indexOf(last),k=j-d,P=p.slice(k,j+1);return {d,last,cap,k,j,hot:J-k-1,seed:P.slice(1).map((x,i)=>x-P[i])};});
const results=[];
function interval(S){let out=[];for(let x of S){if(!out.length||x!==out.at(-1)[1]+2)out.push([x,x]);else out.at(-1)[1]=x;}return out;}
for(const x of inputs){
 const {d,last,cap,seed,hot}=x, q=seed.slice(0,-1);let A=q, tolls=[];
 if(hot===seed.length-1)while(A.length){tolls.push(A.at(-1));A=A.slice(1).map((v,i)=>Math.abs(v-A[i]));}
 const max=tolls.reduce((x,y)=>x+y,0);
 const values=[];
 for(let G=2;G<=560;G+=2){let a=seed.slice();a[hot]=G;const y=fold(a,d-1);if(tolls.length&&tolls.reduce((x,t)=>Math.abs(x-t),G)!==y)throw Error('tolls');values.push([G,y]);}
 results.push({d,last,cap,hot,ones:tolls.filter(x=>x!==0),total:max,at248:values.find(t=>t[0]===248)[1],good:interval(values.filter(v=>v[1]<=cap).map(v=>v[0])),values});
}
return {p,inputs,results};
})();
function tail(seed,hot){let A=seed.map((b,i)=>[+(i===hot),i===hot?0:b]);let L=0;
 while(A.length>1){const B=[];for(let j=0;j+1<A.length;j++){let a=A[j+1][0]-A[j][0],b=A[j+1][1]-A[j][1];if(a<0){a=-a;b=-b;}if(a===0)b=Math.abs(b);else L=Math.max(L,-b);B.push([a,b]);}A=B;}
 return [L,...A[0]];
}
const Q=data.p.filter(x=>x>=191913031&&x<=191913871);
if(Q.length!==49)throw Error('prime count');
for(const m of [2,3,5,7,11,13,17])if(new Set(Q.map(x=>x%m)).size!==m-1)throw Error(m);
for(let i=0;i<data.inputs.length;i++){const x=data.inputs[i],z=data.results[i],t=tail(x.seed,x.hot);
 if(!z.values.filter(([G])=>G>=t[0]).every(([G,y])=>y===t[1]*G+t[2]))throw Error(t);
 console.log(z.d,z.at248,z.good,t);
}
```
