# Exact raw caps 16, 18, 20 at zoom alphabets 9, 10, 11

The [all-pair inverse automaton](https://github.com/eliottcassidy2000/math/blob/34d812f1d720b093db24d15a6b3bc3420d94bb5d/research/euclid-gilbreath-nonbinary-zoom-sharp-raw-cap.md) has exact next three thresholds:
```
F(9)=16, F(10)=18, F(11)=20.
```
The upper bounds are [Hadamard's odd-factor carrier](https://github.com/eliottcassidy2000/math/blob/b0268fb8a04675acb580e9ba8dc36cdf4e3b7f09/research/hadamard-gilbreath-nonbinary-zoom-odd-factor-universal-carrier.md). The lower bounds use explicit rejected words of lengths 26,29,67 at caps 15,17,19, respectively. These are offline exclusions for all possible raw pair distances, not online strategy failures. The [general two-forbidden-base upper bound for odd parts at least 13](https://github.com/eliottcassidy2000/math/blob/82f48a40054497e476fa85dcb9df0dfaeb754bc7/research/erdos-gilbreath-offline-zoom-two-forbidden-all-odd-moduli.md) explains why extrapolating this equality to all B is wrong.

The first rejected word was also found by the inclusion-minimal subset audit; the other two by a beam search. Neither search heuristic is assumed sound for a negative answer: the displayed words are independently rejected using literal exhaustive pair transitions. A rejected word alone excludes every smaller cap by monotonicity.

## Direct replay of all three offline witnesses

```js
function replay(B,C,w){let n=C+1,S=Array.from({length:n*n},(_,i)=>i);for(let k=0;k<w.length;k++){let q=w[k],T=new Set(),last=false;for(let i of S){let a=Math.floor(i/n),b=i%n;for(let c=0;c<n;c++)if(Math.abs(Math.abs(a-b)-Math.abs(b-c))===q){last=true;for(let d=0;d<n;d++)if(Math.abs(Math.abs(b-c)-Math.abs(c-d))===q)T.add(c*n+d)}}if(k===w.length-1)return last;S=[...T];}return true;}
const words=[[9,15,[5,7,8,9,5,9,7,9,5,7,6,9,7,9,5,9,3,9,5,9,5,9,3,9,3,9]],[10,17,[10,5,10,7,10,5,10,5,10,6,10,5,10,5,10,7,10,5,10,6,9,6,10,5,10,6,10,4,10]],[11,19,[11,8,11,7,11,6,9,8,11,9,11,6,11,7,11,4,11,6,11,6,11,6,11,6,11,6,11,7,11,6,8,10,11,11,4,11,8,10,11,6,8,11,11,4,11,11,9,11,11,4,11,8,6,11,10,8,11,11,4,11,10,8,11,5,11,4,11]]];
for(let [B,C,w] of words)if(replay(B,C,w))throw Error(["unexpected lift",B,C,w]);
```

## Online classification census, every B=3…64

For comparison, at cap 2B−3 the full zero-preview winning set is empty for every B=3,…,64. At cap 2B−2 it consists exactly of ordered pairs at distance B whose lower endpoint x satisfies x+1 nonzero modulo the odd part of B. If that odd part is one the set is empty. All other distances are eliminated. Hence in this tested range the unrestricted **online** threshold is 2B−2 at nondyadic B, 2B−1 at powers of two (the pair-constant construction is always online at the latter cap).

This strengthens the [earlier zero-preview finite audit](https://github.com/eliottcassidy2000/math/blob/2ee5bab60dd1a9eb3c0e3a744557afbf0ebae4f8/research/littlewood-gilbreath-nonbinary-zoom-online-all-pair-distance-dyadic-audit.md) by verifying all alphabets through 64 and both caps. The unrestricted online fixed point must survive every possible next q with some legal successor; unlike the offline word audit, an adversary can adapt q to the chosen pair. The count at cap 2B−2 is 2(B−2^v2(B)); the exact pair description agrees with the odd quotient. This follows from the following finite checks, not an unbounded classification theorem.

```js
function win(B,C){let n=C+1,N=n*n,S=new Uint8Array(N).fill(1),del=[];let check=(a,b,q)=>{let d=Math.abs(a-b);for(let k of q===0?[d]:[d-q,d+q]){if(k<0||k>C)continue;for(let c of k?[b-k,b+k]:[b]){if(c<0||c>C)continue;for(let h of [k-q,k+q]){if(h<0||h>C)continue;if(c+h<=C&&S[c*n+c+h]||c-h>=0&&S[c*n+c-h])return true;}}}return false;};for(;;){let bad=[];for(let a=0;a<n;a++)for(let b=0;b<n;b++){let i=a*n+b;if(!S[i])continue;for(let q=B;q>=0;q--)if(!check(a,b,q)){bad.push(i);break;}}if(!bad.length)break;for(let i of bad)S[i]=0;del.push(bad.length);}return {S,n,del,count:S.reduce((s,x)=>s+x,0)}}
for(let B=3;B<=64;B++){
 let a=win(B,2*B-2),v=win(B,2*B-3),odd=B;
 while(odd%2===0)odd/=2;
 if(v.count!==0)throw Error(["lower online",B]);
 for(let i=0;i<a.S.length;i++){
  let x=Math.floor(i/a.n),y=i%a.n;
  if(Boolean(a.S[i])!==(Math.abs(x-y)===B&&(Math.min(x,y)+1)%odd!==0))throw Error(["pair",B,x,y]);
 }
}
```

Here check enumerates the cross difference k=d±q, its two physical signs, and successor distance h=k±q, so it is exactly the same transition as the literal exhaustive replay. The synchronous pruning terminates at the greatest closed set. This gives an all-length game certificate at each finite alphabet, not an all-alphabet proof.

## Three archival lenses

- [October chess fortress greatest-fixed-point theorem](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/01-canon/theorems/THM-4613-chess-fortress-certificates-as-greatest-fixed-points-and-the-optionality-asymmetry.md): the closure quantifier is a trap, not a sample of winning lines. This is the literal online certificate.
- [Cauldron Schur removal game](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/hypotheses/HYP-2189-cauldron-schur-removal-game.md): allowing a state sacrifice can alter the game threshold. A fixed rejected word must kill all carriers, not merely force one local repair.
- [Exact ternary inverse Collatz lookahead game](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/collatz_ternary_exact_lookahead_games_20261211.md): distinguishes an adversarial reveal/commit sequence from a fixed full word; preserving this exact quantifier keeps the offline threshold separate from the online census.

No implication for actual prime-gap adjacency or the Gilbreath leading wall follows from the bounded integer-tape inverse alone.
