# An all-scale cover law for finite Gilbreath switch clusters

Extend the [nearby-switch analysis](https://github.com/eliottcassidy2000/math/blob/d79a6b34537653971654acbbe2e10678a662dd76/research/gilbreath-nearby-switch-exact-cancellation-and-carry-budget.md) to any finite arrangement of switch pulses, including mixed parity. Work on the zero-padded switch tape, ignoring extra pins and pair constraints. Let T be an even power of two strictly larger than the diameter of the support. Let F(H) be the sum of minimum path vertex covers for layers 0 through H−1. Then for every m≥1,
```
F(2^m T) = F(2T) + ((3^(m-1)−1)/2)(F(4T)−F(2T)).
```
In particular two finite covers determine all sufficiently large dyadic horizons. It is possible to compute the first two covers by direct passes of size depending on cluster diameter, not on the requested horizon.

**Proof.** At layer j+sT with 0≤j<T, first form y=(1+S)^j a. Its support is in a fixed interval of length at most 2T−1 since the original span was less than T. The characteristic-two identity (1+S)^T=1+S^T says that the new row XORs translates of y by indices in the Lucas mask of s, spaced in blocks of T. Distinct runs of selected indices do not interact: their final translates end at least one zero edge before the next run starts.

Write y as two T-blocks L,R, padding with zeros. A run of h consecutive indices gives the word L, (L XOR R) repeated h−1 times, R. Let its cover be C(h). For h≥2 this is affine in h. If the repeated middle block contains a zero, cut each copy there and use additivity across zero edges: only the fixed two end contributions and the number of identical interior blocks matter. If the middle block is all ones, inserting another block length T increases the cover of the joined one-run by T/2, since T is even. Write this affine function as A h+B on h≥2.

For even s=2v every selected index is isolated, so its cost is C(1) times the weight of the mask of v. For odd s=2v+1 every run has even length, so its cost is 2A times that same weight plus B times the number of runs in the mask of v. Sum over v<2^(m−1). Total weight is 3^(m−1) by the binary-digit product; total run count is (3^(m−1)+1)/2, since even rows contribute weight and odd rows contribute the preceding run count. For each j the result is affine in 3^(m−1), and remains so after summing j. Interpolating at m=1,2 gives the result. This is a transfer of the marked XOR overlap calculus, not a claim that simply counting switches gives the answer.

The replay checked 511 nonempty patterns of width at most nine, a selection including both parity rails. The tests below assert the theorem only at m≥1. This counts static cover cost in the cap-three model; it does not establish that cap on the infinite prime wall.

~~~js
function D(a){return a.slice(1).map((x,i)=>x^a[i]);}
function C(a){let z=0;for(let j=0;j<a.length;){if(!a[j]){j++;continue;}let k=j+1;while(k<a.length&&a[k])k++;z+=Math.ceil((k-j)/2);j=k;}return z;}
function cost(a,T){let z=0;for(let t=0;t<T;t++){z+=C(a);a=D(a);}return z;}
let tests=0;for(let mask=1;mask<512;mask++){let a=Array.from({length:9},(_,i)=>(mask>>i)&1);while(!a.at(-1))a.pop();let T=2**Math.max(1,Math.ceil(Math.log2(a.length)));const A=[...Array(8*T).fill(0),...a,...Array(8*T).fill(0)];const F=Array.from({length:4},(_,m)=>cost(A,2**m*T));for(let m=1;m<4;m++){if(F[m]!==F[1]+(3**(m-1)-1)/2*(F[2]-F[1]))throw Error(mask);tests++;}}console.log({tests});
~~~
