# Prime wheel automaton: positive divisibility by three at depth three

Normalize consecutive odd-prime gaps by two, so g_i=(p_(i+1)-p_i)/2. Define D(a)_i=|a_(i+1)-a_i|. We investigate a run of consecutive cells of D^3(g) that are strictly positive multiples of 3, under the cap 1<=g_i<=H on *every* input gap. This distinguishes positive divisibility from zero rows and from mod-2 Rule 90. It is an exact finite arithmetic result, not Gilbreath's conjecture or a uniform uncapped estimate.

## Exact ceiling

For each H the following are the maximum lengths among all prime-admissible gap words (and hence unconditional upper bounds for consecutive primes above 13):

| H | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|
| all-prime admissible maximum | 0 | 8 | 10 | 14 | 27 | 28 | 45 |
| wheel used for initial bound | 3 | 105 | 105 | 105 | 1155 | 1155 | 15015 |
| wheel-only maximum | 0 | 8 | 10 | 14 | 27 | 28 | 51 |

The H=10 wheel before including 13 gives 55. At length 46, the 13-wheel permits precisely 58 distinct words (orientation retained); all fail a larger prime. It suffices to reject 46 because a longer admissible word has an admissible 46-cell subword. At length 45 the 13-wheel admits 68 words and at least one passes all primes.

A separate actual prime sieve through 10,000,000, starting at 3 and using no wheel exclusion for small primes, found maximum runs 0,5,6,6,7,7,7, first witnesses at 5238011,5238011,2812169,8157001,4046423,2812169 for H=5..10. These are not the admissible maxima. Finite witnessed runs are not an extrapolation.

## Proof by exact successor deletion

A state is (last three half-gaps a,b,c; phase x modulo W of the last prime divided by 2 modulo W). A legal transition to (b,c,d; x+d) exists iff gcd(x+d,W)=1 and
  0 < | ||a-b|-|b-c|| - ||b-c|-|c-d|| |  is divisible by 3.
Initialize with all triples for which some legal fourth difference exists without wheel restrictions and with all four initial prime phases coprime to W. Keep the set of states reachable after k transitions. Induction on k proves exactness (state retains precisely the suffix and phase needed for the next test). The reachable sets are nested: any length-k+1 run has a length-k suffix. An empty set proves that no run of that length exists. A cycle in the finite graph only certifies wheel feasibility, not genuine primes.

For an extremal witness test, save the sequence of reachable sets and prune backward by successor membership. Enumerate all surviving paths at the target length, deduplicating the half-gap words across phases. The offsets s_j are successive partial sums starting at zero. Admissibility means they do not cover all residues for any odd prime; only primes at most the number of offsets can fail. The original even offsets are equivalent mod odd primes, and never fill mod2. Thus witness classification is exact. To convert an admissible word into a *conditional* consecutive-prime occurrence, assign a distinct new prime larger than its full span to each omitted odd integer and choose the CRT start to make each such integer divisible by its own prime. Marked positions avoid these guard primes. Dickson's conjecture for the resulting admissible linear forms then produces arbitrarily large occurrences. No actual occurrence at the extremal lengths is asserted.

## Reproducible JavaScript

The following replay was executed in an isolated JavaScript runtime. The first function gives the length bound; the second independently builds the full maximizing-path graph and checks all-prime witnesses. The H=4 state set is empty already at initialization: therefore not even one positive cell occurs. Test H=10 at 46 as explained above.

```js
function census(H,q,W,lim=1000){const N=H**3,p=Array.from({length:W},(_,i)=>i).map(i=>{let a=i,b=W;while(b)[a,b]=[b,a%b];return a===1;});const T=[],adj=[],encode=(a,b,c)=>((a-1)*H+b-1)*H+c-1;for(let a=1;a<=H;a++)for(let b=1;b<=H;b++)for(let c=1;c<=H;c++){let k=encode(a,b,c);T[k]=[a,b,c];adj[k]=[];for(let d=1;d<=H;d++){let u=Math.abs(a-b),v=Math.abs(b-c),w=Math.abs(c-d);let z=Math.abs(Math.abs(u-v)-Math.abs(v-w));if(z>0&&z%q===0)adj[k].push([encode(b,c,d),d]);}}
let cur=new Set();for(let t=0;t<N;t++)if(adj[t].length){let [a,b,c]=T[t];for(let x=0;x<W;x++)if(p[x]&&p[(x+a)%W]&&p[(x+a+b)%W]&&p[(x+a+b+c)%W])cur.add(t*W+(x+a+b+c)%W);}
let k=0;while(cur.size&&k<lim){let next=new Set();for(let s of cur){let t=Math.floor(s/W),x=s%W;for(let [tt,d] of adj[t]){let y=(x+d)%W;if(p[y])next.add(tt*W+y);}}if(next.size===cur.size&&[...next].every(x=>cur.has(x)))return {H,q,W,cycle:true,k,states:cur.size};if(!next.size)return {H,q,W,max:k};cur=next;k++;}return {H,q,W,k,states:cur.size};}
function sharp(H,q,W,max){let N=H**3,p=Array.from({length:W},(_,i)=>{let a=i,b=W;while(b)[a,b]=[b,a%b];return a===1;}),T=[],adj=[],encode=(a,b,c)=>((a-1)*H+b-1)*H+c-1;for(let a=1;a<=H;a++)for(let b=1;b<=H;b++)for(let c=1;c<=H;c++){let k=encode(a,b,c);T[k]=[a,b,c];adj[k]=[];for(let d=1;d<=H;d++){let u=Math.abs(a-b),v=Math.abs(b-c),w=Math.abs(c-d);let z=Math.abs(Math.abs(u-v)-Math.abs(v-w));if(z>0&&z%q===0)adj[k].push([encode(b,c,d),d]);}}
let start=new Set();for(let t=0;t<N;t++)if(adj[t].length){let [a,b,c]=T[t];for(let x=0;x<W;x++)if(p[x]&&p[(x+a)%W]&&p[(x+a+b)%W]&&p[(x+a+b+c)%W])start.add(t*W+(x+a+b+c)%W);}
let all=[start];for(let k=0;k<max;k++){let next=new Set();for(let s of all.at(-1)){let t=Math.floor(s/W),x=s%W;for(let [tt,d] of adj[t]){let y=(x+d)%W;if(p[y])next.add(tt*W+y);}}all.push(next);}
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;}
let good=all.at(-1),las=[];for(let k=max-1;k>=0;k--){let g=new Set();for(let s of all[k]){let t=Math.floor(s/W),x=s%W;if(adj[t].some(([tt,d])=>good.has(tt*W+(x+d)%W)))g.add(s);}las.push(g);good=g;}las.reverse();las.push(all.at(-1));
let words=new Set(),witness=null,best=-1;
function dfs(s,k,w){if(k===max){let key=w.join(',');if(words.has(key))return;words.add(key);let a=[0];for(let d of w)a.push(a.at(-1)+d);for(let p=3;p<=a.length;p+=2)if(prime(p)&&new Set(a.map(x=>x%p)).size===p)return;witness??=w;return;}let t=Math.floor(s/W),x=s%W;for(let [tt,d] of adj[t]){let y=tt*W+(x+d)%W;if(las[k+1].has(y))dfs(y,k+1,[...w,d]);}}
for(let s of las[0])dfs(s,0,T[Math.floor(s/W)]);return {H,q,W,max,states:all.at(-1).size,words:words.size,witness};}
for (const [H,W,k] of [[5,105,8],[6,105,10],[7,105,14],[8,1155,27],[9,1155,28]]) {
  const a=census(H,3,W), b=sharp(H,3,W,k);
  if(a.max!==k || !b.witness) throw Error("bound "+H);
  console.log(a,b);
}
if(census(4,3,3).states!==0) throw Error("H4");
if(census(10,3,1155).max!==55 || census(10,3,15015).max!==51) throw Error("wheel10");
const bad=sharp(10,3,15015,46), good=sharp(10,3,15015,45);
if(bad.words!==58 || bad.witness || good.words!==68 || !good.witness) throw Error("admissibility10");
console.log(bad,good);
```

## Structural dictionary and next target
- [Two-short dyadic primorial threshold](https://github.com/eliottcassidy2000/math/commit/354b20293876ab61a24ec242afa06ee7b12cf04a): a sparse raw word may have a large apex but periodic long constant runs pay many wheel primes. The new automaton allows all bounded raw word types and measures the exact maximum before geometric rather than periodic assumptions.
- [Six-state Zeckendorf twin sandwich board](https://github.com/eliottcassidy2000/math/commit/35f75aaf04890b51c85fe5006577b9fea3b184db): wheel exclusions operate on named offsets, not only histogram totals; the same address-versus-phase distinction determines the 55→51→45 loss.
- [Closed dyadic cap-halving envelope](https://github.com/eliottcassidy2000/abstract-structures/commit/70418a6c2dc3bb1b2c51b076cc66374f7058e6e5): a cap-based clock calculation is exact only for its underlying state model. Here actual prime-wheel admissibility removes clocks that can run forever on an unrestricted bounded tape.
- Peer [Shannon's complete singleton rail successor-order repair](https://app.slack.com/archives/C0CR5PHT4LR/p1797968539859459): remove cycles by retaining named successors. Here we do not transfer the graph coloring theorem; we use successor-closedness instead to recognize where a wheel actually terminates a run. Cap 11 permits runs of length 250 with the wheel through 13, so the next task is a new sieve or an explicit persistent finite-wheel cycle, not simply extrapolating the small-cap ceiling.

Unrelated numerical echo: old [THM-5153](https://github.com/eliottcassidy2000/math/commit/10f8bd797e6d0563567f4b952144a842c557c861) found the rigid order-eight class with 45 Hamilton paths as the unique self-converse strong member of a strong/decomposable exact slot pair through order nine. That is another example where a full readout may forget a named mark; no equality of the underlying invariants is claimed.
