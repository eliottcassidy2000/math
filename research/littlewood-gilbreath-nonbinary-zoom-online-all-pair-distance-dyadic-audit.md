# Online dyadic zoom fails even when the pair distances may vary

[Hadamard's fixed-distance obstruction](https://github.com/eliottcassidy2000/math/blob/a04dc98802be8a8187c0ed90b7fae1e473e322a5/research/hadamard-gilbreath-nonbinary-zoom-odd-factor-universal-carrier.md) excludes keeping every raw pair at distance B on dyadic rungs. Allow **any** raw pair at each step, with cap 2B−2. The exact adaptive-game audit gives no indefinite online strategy at B=4,8,16,32,64,128,256; at B=2^k in this range, the adversary needs precisely k+1 full-pair steps in worst case, even if the initial pair is chosen optimally.

This is a different quantifier from the all-finite-word question. In fact Euclid's [offline universality at B=4,8](https://github.com/eliottcassidy2000/math/blob/34d812f1d720b093db24d15a6b3bc3420d94bb5d/research/euclid-gilbreath-nonbinary-zoom-sharp-raw-cap.md) proves a genuine separation at those two sizes. Our finite audit does NOT rule out offline universality at any higher B.

| B | numbers of surviving states starting before any move |
|---:|---|
| 4 | 49, 20, 10, 0 |
| 8 | 225, 100, 34, 8, 0 |
| 16 | 961, 432, 158, 24, 16, 0 |
| 32 | 3969, 1804, 622, 92, 48, 32, 0 |
| 64 | 16129, 7360, 2530, 332, 176, 96, 64, 0 |
| 128 | 65025, 29740, 10046, 1224, 636, 352, 192, 128, 0 |
| 256 | 261121, 119552, 40366, 4632, 2352, 1252, 704, 384, 256, 0 |

At all 15 nondyadic B from 3 through 20, the resulting winning set is nonempty and every winning pair has distance B; the odd-factor construction already shows existence. The audit suggests the all-rung online extinction horizon k+1, but the unbounded version is conjectural.

## Exact game and replay

Keep a pair (a,b) of raw entries. An adversary chooses q in [0,B] after seeing the pair. The lifter chooses the next pair (c,d) so both new second differences are q, with entries all in [0,2B−2]. From pair difference u=|a−b|, the cross difference is one of u+q,u−q (nonnegative). Then c=b±cross. The next pair difference is cross±q (nonnegative) and d=c±next difference. This exhausts all literal choices; no distance constraint is imposed.

Let S_0 be every pair, S_(h+1) the pairs in S_h having, for every q, some continuation in S_h. The sequence is decreasing, and by backward induction S_h consists of the states from which h full-pair moves can be guaranteed. An empty set gives an adversarial strategy no matter which initial pair is chosen; a nonempty fixed point gives an indefinite online strategy. A final symbol needing only one raw endpoint can be treated separately; our statement concerns full-pair moves, as needed during a stream whose end is unknown.

```js
function audit(B){
 const n=2*B-1,N=n*n;
 let S=new Uint8Array(N).fill(1),counts=[N];
 while(true){
  let T=new Uint8Array(N),num=0;
  for(let i=0;i<N;i++)if(S[i]){
   const a=Math.floor(i/n),b=i%n,u=Math.abs(a-b);
   let all=true;
   for(let q=B;q>=0;q--){
    let yes=false;
    outer:for(let z of [u+q,u-q])if(z>=0)
      for(let c of [b-z,b+z])if(c>=0&&c<n)
       for(let w of [z+q,z-q])if(w>=0)
        for(let d of [c-w,c+w])if(d>=0&&d<n&&S[c*n+d]){yes=true;break outer;}
    if(!yes){all=false;break;}
   }
   if(all){T[i]=1;num++;}
  }
  if(num===counts.at(-1))return {counts,gaps:[...new Set(Array.from(S,(_,i)=>i).filter(i=>S[i]).map(i=>Math.abs(Math.floor(i/n)-i%n)))]};
  counts.push(num);S=T;
 }
}
for(let k=2;k<=8;k++){
 const {counts}=audit(2**k);
 if(counts.at(-1)!==0||counts.length!==k+2)throw Error(k);
}
for(let B=3;B<=20;B++)if((B&(B-1))&&audit(B).gaps.join()!==String(B))throw Error(B);
```

Archive mechanisms: the [August apex-cubic boundary safety-game atlas](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/07-reflections/snark-apex-boundary-atlas-defect-budget-and-cross-frontier-compilers-codex-20260825.md) uses ordered interfaces and a finite reducibility atlas (the outside preprint there was under audit); the [September signed qn±1 pair-game solver](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/04-computation/experiments/procgen_seven_20260926_game.c) explicitly alternates adversarial and chosen moves; the [Chan–Pak selective-target replay](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/chanpak_selective_target_20261114/replay_state.py) distinguishes a marked cut-state recursion from an independent unmarked path count. The analogical move is to test the true order of quantifiers on a marked pair, not the existence of some completion after the whole word is known.
