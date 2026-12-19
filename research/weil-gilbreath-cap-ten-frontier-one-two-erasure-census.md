# Which erased row-three reads reopen the cap-ten frontier?

Extends [Littlewood's exact row-three inverse fiber](https://github.com/eliottcassidy2000/math/blob/d544edc6d4e70baf7eaf049e96fd24b5d71ae49d/research/littlewood-gilbreath-row-three-inverse-wheel-seven.md). Use its oriented 46 half-gaps (from 1 through 5), with a reference position set of 47 marks. In the row D³ of length 43 erase one or two entries, keeping every other named entry exact. Number reads starting from zero. All counts concern admissible wheels, not actual consecutive-prime tapes.

| Wheel and span | Number of two-erasure masks with fiber size (size: count) |
|---|---|
| through 7, unrestricted | 2:774, 3:39, 4:46, 6:39, 9:1, 10:2, 12:2 |
| through 7, span 292 | 2:853, 3:41, 4:9 |
| all primes, unrestricted | 2:859, 3:1, 4:42, 6:1 |
| all primes, span 292 | 2:900, 3:1, 4:2 |

The wheel through 47 is already *all-prime admissibility*: 47 marks cannot fill any larger prime's complete residue system, and the positions are all even. It does not certify that skipped positions are composite, or that the 47 marks are prime.

On the 7-wheel the only individual fragile reads are 3,10,42 (fibers 4,3,6). On the full wheel only read 42 is individually fragile and its two extra tapes have span 288, obtained by replacing terminal offset 292 by 288. Thus the span check repairs every single erasure. It does not repair every double erasure:
- {8,12}: offset 60 can move to 58 independently of the old 78-to-82 flip. Four full-span tapes.
- {12,16}: one extra full-span tape, simultaneously replacing offsets (88,96,100) by (82,88,96) in the original. Three tapes.
- {41,42}: offset 282 can move to 288 independently of the old flip, yielding four full-span tapes; the two shortened tapes also survive if the span is not pinned.

These are the only three full-span double failures over the full wheel. So a named prior can repair every single missing read without giving the corresponding two-read correction. The exact witnesses distinguish two independent local toggles from a jointly emerging three-position move.

## Three transfer checks

- The [Pascal mixed-insertion law](https://github.com/eliottcassidy2000/math/blob/0a0c0765b2a13e71c9e006dd316a962c1e539f53/research/weil-gilbreath-multi-insertion-pascal-running-xor.md) gives an exact mixed parity response for optional labels; the independent pair {8,12} gives a small physical gap-board benchmark for comparing that weaker readout with a full integer read.
- In the [anchored Haar pencil](https://github.com/eliottcassidy2000/math/blob/0e0a6217d6c7a16b56cd5dccd19dd2de030669dd/01-canon/theorems/THM-3505-r5-projective-slope-pencil-and-anchored-haar-basis.md), what survives depends on named coordinates, not just their number. Here equal numbers of omitted coordinates likewise give different fiber sizes; no linear basis theorem transfers to unsigned differences.
- In the [Pollock sharp height fence](https://github.com/eliottcassidy2000/math/blob/c6866d9f6ab388725e8f1d5557712e1ea8155756/research/pollock-pinned-cube-sharp-height-fence-and-unit-motion-cost.md), a local relaxation behaves differently when the integer size envelope is imposed. Here the exact span as a side observation removes the terminal two-tape extension but leaves the nonterminal pair tests.

## Replay

The local transition checks the new depth-three cell against its reference unless erased. Each prefix has a unique path; the masks precisely test the full occupied wheel. Hence the replay exhausts all cap-ten tapes without assuming a bound on the span beyond the cap.

```js
const pos=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292];
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const W=D(D(D(D(pos).map(x=>x/2))));
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47];
function walk(H,P){
 const F=P.map(p=>(1n<<BigInt(p))-1n);let N=0,S=0;
 function dfs(g,s,m){
   if(g.length===46){N++;S+=+(s===292);return;}
   for(let a=1;a<=5;a++){
     if(g.length>=3&&!H.includes(g.length-3)&&D(D(D([...g.slice(-3),a])))[0]!==W[g.length-3])continue;
     const z=s+2*a,n=m.map((x,i)=>x|(1n<<BigInt(z%P[i])));
     if(n.some((x,i)=>x===F[i]))continue;
     g.push(a);dfs(g,z,n);g.pop();
   }
 }
 dfs([],0,P.map(()=>1n));return [N,S];
}
for(const Q of [P.slice(0,3),P]){
 const h={},f={},one=[],bad=[];
 for(let i=0;i<W.length;i++){
   const a=walk([i],Q);if(a[0]!==2)one.push([i,...a]);
   for(let j=i+1;j<W.length;j++){
      const [n,s]=walk([i,j],Q);
      h[n]=(h[n]??0)+1;f[s]=(f[s]??0)+1;
      if(Q.length>3&&s>2)bad.push([i,j,s]);
   }
 }
 console.log({h,f,one,bad});
}
```
