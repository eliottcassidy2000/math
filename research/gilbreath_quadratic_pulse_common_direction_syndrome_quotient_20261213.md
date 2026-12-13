# Quadratic pulse seams: split off the common symplectic factor, then read one syndrome

The [signed-phase prefix calculation](https://github.com/eliottcassidy2000/math/commit/f9d94af4ba33fb201196dede7767ea74aeb51649) handles an arbitrary collection of dyadic blocks by Gauss-sum moment inversion. Here is a complementary **exact reduction before that calculation**. It factors out every common direction of the blocks, but the radical part must be read as a syndrome, not discarded. The statement is about the quadratic optimization on an already certified binary strip, not a method to force primes into one.

## The quotient formula

Let V be a binary vector space, q(0)=0 a quadratic form, and B its alternating polarization. Let the tested set D⊂V be invariant under translation by a fixed subspace W. For an ordinary binary prefix of length N, use the low e₀ address bits, e₀=v₂(N); every dyadic piece of the prefix is a union of W cosets. The same proof works for marked unions of flats or any W-invariant subset.

Put R=rad(B restricted to W), e=dim R. Pick a symplectic summand S of W with rank r=dim S, so W=S⊕R and V=S⊥S^⊥ (an internal orthogonal sum). Choose a complement Y to R inside S^⊥. Each x has a unique decomposition s+r₀+y. Put T=D∩Y; W-invariance makes this an exact transversal for D/W. Define the coupling mark
```text
χ(y)(r₀) = B(y,r₀),       χ:Y→R*
β = q|_R + ℓ|_R.
```
The restriction q|_R is linear because B vanishes on R×R. Then for any linear correction ℓ,
```text
W_D(ℓ) = [sum_s (−1)^(q(s)+ℓ(s))] · 2^e
         · sum_{y∈T, χ(y)=β} (−1)^(q(y)+ℓ(y)).
```

**Proof.** Translation by W supplies all s and r₀ independently above a fixed y. There are no cross terms with S since r₀,y∈S^⊥. For r₀ the exponent is the linear character (q|_R+ℓ|_R+χ(y))(r₀). Its sum is 2^e when that character vanishes and zero otherwise. The remaining factor over S is nondegenerate and always has magnitude 2^(r/2). Thus every linear correction chooses exactly one syndrome lane; biases in different lanes can never be added by that correction. This is the more general form of the nonvanishing obstruction from a radical that the two blocks share.

## Optimization and exact counts

With a freely chosen constant correction, let M be the greatest absolute bias over a single lane of T and all corrections on Y. Then the exact pulse minimum is
```text
(|D| − 2^(r/2+e) M)/2 .
```
There are at most 2^rank(χ) nonempty usable lanes. The coupling map is intrinsic on V/W: its dual has kernel R∩rad(B on V), so the rank is independent of the chosen transversal and symplectic summand. A lane intersects each original dyadic block in an affine flat or nothing, so the earlier phase algorithm can be run on the smaller lane. Each lane lies in an affine copy of ker χ; on restriction to a lane, the linear corrections on the ambient Y have fibers of equal size. For free corrections, there are 2^r lifts per optimizing (lane, linear correction on Y), and a unique global constant for a nonzero bias.

The whole **signed distribution** is also exact: for any bias b occurring on Y in one fixed syndrome, among its lifts on S the contributions +2^(r/2+e)b and −2^(r/2+e)b have multiplicities (2^r+2^(r/2))/2 and (2^r−2^(r/2))/2, respectively. This follows by summing the S Walsh values over ℓ|_S: their sum is 2^r from s=0 and they all have equal absolute value. Empty lanes simply give bias zero. If affine pins constrain the *linear* correction but the global constant is still free, project the permitted ℓ to (ℓ|_R,ℓ|_Y). The same absolute optimization applies on the projected affine set, and one counts lifts by the size of its constant-dimensional S-fibers. The stated signed multiplicities are for unconstrained S; they need not survive affine pinning.

When χ is injective, every nonempty lane is a singleton. Thus M=1 for nonempty D and the minimum is explicit without a Gauss-sum search. Conversely, when χ=0, all tested blocks lie in one nonempty lane, and the radical contributes a pure factor but only for one value of ℓ|_R. This distinguishes a shared direction that really factors out from one that selects alternatives.

### Two checks with different mechanisms

| Prefix | Fixed quadratic | (r,e) | Syndrome lane sizes | Maximum absolute bias | Minimum pulses | Optimizing affine corrections |
|---|---|---:|---|---:|---:|---:|
| 192 = 128+64 | x₀x₁+x₂x₃+x₄x₅+x₆x₇ | (6,0) | 3 | 24 | 84 | 64 |
| 48 = 32+16 | x₀x₄+x₁x₅+x₂x₃ | (2,2) | 1,1,1 | 8 | 20 | 48 |

In the second example each dyadic block on its own has magnitude 8, but they cannot contribute simultaneously: the first contains two occupied lanes of the coupling chart and the second occupies the remaining lane. The full-prefix Walsh signs do not need solving until after this lane partition. The seven-address sign example in the source is still genuinely needed when the shared translation space is zero: this reduction does not remove all seam obstructions.

This is the same marked-port distinction as the [cross-fold register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md) and the [two-sheet complement fibre](https://github.com/eliottcassidy2000/math/blob/0e48f2e6d9ebcf987a5f106b4c40f5de01dad1dc/05-knowledge/hypotheses/HYP-3486-lrc14-random031-seam-complement-fiber-graph.md): the part common to both sheets splits, while a retained coupling determines which continuation is possible. It is not a numerical equivalence between runner speeds and Gilbreath gaps.

## Replay

The signed histogram is compared with direct Walsh enumeration for 1,610 cases: all quadratic graphs and all prefix lengths up to dimension four, and 512 random affine unions with noncoordinate W in dimension five. Both named examples are rechecked at full size.

```js
const dot=(x,y)=>{let p=0;for(let t=x&y;t;t&=t-1)p^=1;return p;};
const span=v=>v.reduce((a,b)=>a.concat(a.map(x=>x^b)),[0]);
function add(h,x,n){h.set(x,(h.get(x)??0)+n);}
function direct(m,Q,D){const h=new Map;for(let l=0;l<1<<m;l++){const B=[...D].reduce((s,x)=>s+(dot(l,x)^Q(x)?-1:1),0);add(h,B,1);}return h;}
function quotient(m,Q,D,W){
 const B=(a,b)=>Q(a^b)^Q(a)^Q(b);let R=W.slice(),S=[];
 while(true){let pair=null;for(let i=0;i<R.length;i++)for(let j=i+1;j<R.length;j++)if(B(R[i],R[j]))pair=[i,j];if(!pair)break;
 const [i,j]=pair,u=R[i],v=R[j];S.push(u,v);R=R.filter((_,k)=>k!==i&&k!==j).map(x=>x^(B(x,v)?u:0)^(B(x,u)?v:0));}
 const Y=[];let C=[...S,...R];for(let j=0;j<m;j++){
 let x=1<<j;for(let a=0;a<S.length;a+=2){const u=S[a],v=S[a+1];x^=(B(x,v)?u:0)^(B(x,u)?v:0);}
 if(!span(C).includes(x)){Y.push(x);C.push(x);}}
 const V=span(Y), lanes=Array.from({length:1<<R.length},()=>[]);for(let j=0;j<V.length;j++)if(D.has(V[j])){const z=R.reduce((s,r,i)=>s|(B(V[j],r)<<i),0);lanes[z].push(j);}
 const hist=new Map,r=S.length,e=R.length,mag=1<<(r/2),scale=mag*(1<<e),nP=((1<<r)+mag)/2,nN=((1<<r)-mag)/2;
 for(const lane of lanes)for(let l=0;l<V.length;l++){
 const b=lane.reduce((s,x)=>s+(dot(l,x)^Q(V[x])?-1:1),0);add(hist,b*scale,nP);if(nN)add(hist,-b*scale,nN);}
 return {hist,r,e,occupied:lanes.filter(x=>x.length).map(x=>x.length)};
}
function stats(h,N){const bias=Math.max(...[...h.keys()].map(Math.abs));return {bias,pulses:(N-bias)/2,optimizers:bias?(h.get(bias)??0)+(h.get(-bias)??0):2*h.get(0)};}
function graph(m,edges){return x=>edges.reduce((q,[i,j])=>q^((x>>i&1)&(x>>j&1)),0);}
function prefix(n){return new Set(Array.from({length:n},(_,x)=>x));}
function chk(m,Q,D,W){const u=quotient(m,Q,D,W),v=direct(m,Q,D);if(u.hist.size!==v.size||[...v].some(([x,n])=>u.hist.get(x)!==n))throw [m,W,D,u,v];return {r:u.r,e:u.e,occupied:u.occupied,...stats(u.hist,D.size)};}
let ct=0;for(let m=1;m<=4;m++){const E=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)E.push([i,j]);for(let mask=0;mask<(1<<E.length);mask++)for(let n=1;n<=1<<m;n++){
 let e=0;while(n%(2**(e+1))===0)e++;
 chk(m,graph(m,E.filter((_,i)=>mask>>i&1)),prefix(n),Array.from({length:e},(_,j)=>1<<j));ct++;
}}
let seed=184;function rnd(n){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%n;}
for(let i=0;i<512;i++){const m=5, W=[];for(let k=rnd(6);W.length<k;){const x=rnd(32);if(!span(W).includes(x))W.push(x);}const D=new Set;
 const S=span(W);for(let k=1+rnd(7);k;k--){const x=rnd(32);for(const y of S)D.add(x^y);}
 const E=[];for(let a=0;a<m;a++)for(let b=a+1;b<m;b++)if(rnd(2))E.push([a,b]);chk(m,graph(m,E),D,W);ct++;}
console.log({ct,fullRank:chk(8,graph(8,[[0,1],[2,3],[4,5],[6,7]]),prefix(192),[1,2,4,8,16,32]),injective:chk(6,graph(6,[[0,4],[1,5],[2,3]]),prefix(48),[1,2,4,8])});
```
