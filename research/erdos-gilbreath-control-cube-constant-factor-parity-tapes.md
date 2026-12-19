# A constant-factor construction of tapes defeating every cap-two control

**Proved for the synthetic parity problem.** [Euler's exact small widths](https://github.com/eliottcassidy2000/math/blob/5f9366235f2e4a7b5c9c0d944e11da3788f8159f/research/gilbreath-shortest-parity-tapes-covering-control-cube.md) leave the general growth open. Let N(t) be the shortest parity tape whose entire cap-two fiber defeats every t-push control. Let M be the least power of two at least t. For t≥3,
```
2^(t+1) + 2^t/M − 2  <= N(t) <= 8·2^t.
```
When t=M or M−1 the upper bound improves to **3·2^t−M−1**. In particular the growth is order 2^t, without the factor t paid by moving to the next signature one at a time.

Use the [Pascal collision law](https://github.com/eliottcassidy2000/math/blob/7a4870590e84e764a1e9c19cad00986aefc88e7c/research/gauss-gilbreath-run-control-collision-pascal-divisibility.md): at every even-run start read the prefix sum of x^j at preceding odd sites in R=F₂[x]/(1+x)^t. The tape defeats all t-push controllers exactly when these run signatures cover R. Here x has period M as a multiplier.

## Lower bound: long alternation repeats its signatures

Consecutive run starts are separated by at least two positions. Call a gap of size at least three a break. Between breaks, starts are exactly two apart, and each new signature adds the intervening single x-power. In M consecutive transitions along such a block, each of the M/2 intervening residues is used twice. The increments sum to zero and repeat, so at most M signatures occur per block. To see 2^t different signatures needs at least 2^t/M blocks, hence at least 2^t/M−1 breaks. Counting at least 2^t starts, the basic two positions per gap plus one extra per break yields the lower bound.

## Upper bound: tile the signatures, then bridge the small tiles

Let L be the largest power of two at most ceil(t/2)+1. The alternating tape with L run starts has length 2L−1, starting and ending with 0. Place its beginning at index 0 modulo M. Its signature offsets are the consecutive partial sums of x,x^3,…,x^(2L−3). These L−1 generators are independent: in y=1+x coordinates, x^(2j+1)=x(1+y²)^j, triangular with distinct top degrees 2j<t. The nonzero partial sums are therefore independent too. Assign those L−1 sums to the L−1 nonzero elements of a vector space of size L and extend linearly to R. The L offsets cover the quotient once, so their translates by the kernel tile R. Lay down one alternating block for each kernel element, with that element its entering signature.

Put successive block starts 2M apart. There is room after the last 0 for t consecutive free bits and a forced 1 just before the next block: 2(L−1)≤M−2 for t≥3. A set of t consecutive x-powers is a basis of R; the free bits can make the next entering signature arbitrary after accounting for the forced 1. The forced 1 is necessary for the next 0 to be a run start. All unused bridge sites are zero. The total width is at most 2M(2^t/L−1)+2L−1, at most 8·2^t since L≥M/4.

## Dyadic and one-below-dyadic: tile with a whole cycle

For t=M or t=M−1, all m=M/2 odd-power generators in one sweep are independent. Take M run starts instead of L. The offsets of the alternating block are p_i and p_i+v for 0≤i<m, where p_i are first-sweep partial sums and v is the sum of the entire sweep. The vectors p_1,…,p_(m−1),v are independent. Map p_i to the m distinct binary labels in a space of size m (p_0 maps to zero) and v to one new bit. Now the offsets tile by kernel translates with M marks per block. Bridge over a stride of 3M instead of 2M: after the last block site at offset 2M−2, at least M positions remain free before the forced 1. The width is 3M(2^t/M−1)+2M−1 = 3·2^t−M−1.

These are upper constructions, not new exact minimum widths. For t=5 the construction gives a 119-site witness and the lower bound is 66. For t=8 it gives 759 and the lower bound is 542. This is a synthetic all-controller obstruction and gives no claim that such tapes occur on the prime-2 wall.

## Replay

The recipe below builds the tile projection by elimination, solves the bridge in one precomputed basis lookup, and verifies coverage. The proof uses the precise position of each bridge bit, as in the archive's [marked staircase address](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md).

```js
function synth(t){
 const B=1<<t;let M=1;while(M<t)M*=2;
 const pow=[1];for(let i=1;i<M;i++)pow.push((pow[i-1]^(pow[i-1]<<1))&(B-1));
 const special=t>=M-1,m=M/2;
 let L=1;while(L*2<=Math.ceil(t/2)+1)L*=2;if(special)L=M;
 const s=[0];for(let i=0;i<L-1;i++)s.push(s.at(-1)^pow[(2*i+1)%M]);
 const piv=new Uint32Array(t),img=new Uint32Array(t);
 function reduce(v,w){for(let i=t-1;i>=0;i--)if(v>>i&1&&piv[i]){
  v^=piv[i];w^=img[i];}return [v,w];}
 function add(v,w){const [u,z]=reduce(v,w);if(!u){if(z)throw Error('projection');return;}
  const i=31-Math.clz32(u);piv[i]=u;img[i]=z;}
 if(special){for(let i=1;i<m;i++)add(s[i],i);add(s[m],m);}
 else for(let i=1;i<L;i++)add(s[i],i);
 const tile=[];for(let b=0;b<B;b++)if(reduce(b,0)[1]===0)tile.push(b);
 const lookup=new Uint32Array(B);
 for(let b=0;b<B;b++){let v=0;for(let i=0;i<t;i++)if(b>>i&1)v^=pow[(2*L-1+i)%M];lookup[v]=b;}
 const stride=(special?3:2)*M,W=Array(stride*(tile.length-1)+2*L-1).fill(0);
 for(let j=0;j<tile.length;j++){
  const start=j*stride;for(let i=1;i<2*L-1;i+=2)W[start+i]=1;
  if(j+1===tile.length)break;
  W[start+stride-1]=1;
  const b=lookup[tile[j]^s.at(-1)^tile[j+1]^pow[M-1]];
  for(let i=0;i<t;i++)W[start+2*L-1+i]=b>>i&1;
 }
 let v=0,last=1;const seen=new Set();
 for(let i=0;i<W.length;i++){const b=W[i];if(b)v^=pow[i%M];else if(last)seen.add(v);last=b;}
 if(seen.size!==B)throw Error([t,seen.size]);return W.length;
}
for(let t=3;t<=14;t++)synth(t);
if(synth(5)!==119||synth(8)!==759)throw Error('length');
```
