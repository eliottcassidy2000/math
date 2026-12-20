# The cap-nine strict depth-two ceiling has exactly eight admissible words

The [positive-only three-prime wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-positive-depth-two-mod-three-wheel.md) gives 16 as the strict ceiling, and one admissible witness. Retain every edge that attains the optimum, rather than one continuation: above 19 the complete list reduces to **four reversal classes**, namely three divisible classes of spans 222,222,228 and one mixed class of span 172. Only eight oriented words can attain 16. All eight are genuinely prime-admissible, but no actual occurrence is asserted.

Write g for the half-gaps, d=|g_next−g| and D=|d_next−d|. Require g≤9 and every D to be positive and divisible by 3. For a fixed common first-difference residue r, the all-starts longest-path DP gives maxima 16,16,3 for r=0,1,2. At the 16 ceiling the wheel 105 gives 16 oriented candidates at r=0 and two at r=1. Both 11 and 13 independently kill the same ten r=0 words. The remaining six and both mixed words survive every prime. Indeed it suffices to test through 19, as there are exactly 19 sites. Track reversal only *after* recording the wheel residues: reversing a word transforms a legal start x into −x−span, not generally into x.

Here are representatives, with the exact ordinary Hardy–Littlewood singular series **relative to row A**, for the 19 required prime sites only.

| Class | Oriented representative | Span | Relative singular series |
| --- | --- | ---: | ---: |
| A | 6,3,9,6,6,9,9,3,3,6,6,9,9,6,6,9,3,6 | 228 | 1 |
| B | 3,3,9,6,6,9,9,3,3,6,6,9,9,6,6,9,3,6 | 222 | 3211/10368 |
| C | 3,3,9,6,6,9,9,6,6,3,3,9,9,6,6,9,3,6 | 222 | 16055/41472 |
| D | 9,2,1,5,4,8,1,5,4,8,7,3,2,6,7,3,2,9 | 172 | 86387/104448 |

The shortest class is not the largest by the 19-site singular series. The exact ratio for C versus B is 5/4, all of it from the marked prime 17; every other local count agrees. The common site count and the largest span let all relative products cancel above 228. Requiring *consecutive* primes also imposes interior compositeness; the displayed ratios are not frequencies of consecutive windows.

## Conditional sharpness for consecutive primes

Assuming the simultaneous-prime conjecture for admissible systems of linear forms, every one of the eight words occurs infinitely often **with no extra prime inside the span**. For each unwanted odd site offset (equivalently, each unselected even offset from an odd start) assign its own distinct prime larger than 228 and prescribe the starting point to make that site divisible by its assigned prime. Also prescribe an odd start. CRT gives one progression x≡b mod M. None of the wanted offsets is killed by any assigned prime because all offset differences have magnitude ≤228. For primes outside M the forms Mt+b+a for wanted a inherit the admissibility of the offsets, since M is invertible there. The resulting system is admissible and prime values for it at large t force all unwanted sites composite. This transfers the exact all-prime-admissibility check to an explicit conditional consecutive result without treating prime pairs as independent.

## Replay

The following enumerates every optimal path, recording the named initial phase and each appended gap. A legal first pair already fixes the previous first difference, so its length is two gaps plus the computed number of D cells. The cycle check uses a temporary mark; the three finite reachable graphs are acyclic. Replay at H=9 with W=105:

```js
function maximal(H,r,W=105){let U=x=>(x%3)&&(x%5)&&(x%7);let l=new Map;function dp(x,g,d){let z=x+'|'+g+'|'+d;if(l.has(z))return l.get(z);l.set(z,-Infinity);let m=0;for(let t=1;t<=H;t++){let e=Math.abs(t-g),y=(x+2*t)%W;if(U(y)&&e%3===r&&e!==d){const n=dp(y,t,e);if(n===-Infinity)throw 'cycle';m=Math.max(m,n+1);}}l.set(z,m);return m;}let n=0,a=[];for(let x=0;x<W;x++)if(U(x))for(let g=1;g<=H;g++)for(let f=1;f<=H;f++){let y=(x+2*f)%W,z=(y+2*g)%W,d=Math.abs(g-f);if(!U(y)||!U(z)||d%3!==r)continue;let m=dp(z,g,d);if(m>n){n=m;a=[];}if(m===n)a.push([x,z,g,d,[f,g]]);}let words={};function build(b,m){let [x,y,g,d,w]=b;if(!m){(words[w.join(',')]??=[]).push(x);return;}for(let t=1;t<=H;t++){let s=(y+2*t)%W,e=Math.abs(t-g);if(U(s)&&e%3===r&&e!==d&&dp(s,t,e)===m-1)build([x,s,t,e,[...w,t]],m-1);}}for(let b of a)build(b,n);return {n,words};}
const offsets=w=>w.split(",").reduce((a,g)=>[...a,a.at(-1)+2*Number(g)],[0]);
const marks=(w,p)=>p-new Set(offsets(w).map(x=>x%p)).size;
const ps=Array.from({length:227},(_,i)=>i+2).filter(p=>{
  for(let d=2;d*d<=p;d++)if(p%d===0)return false;
  return true;
});
for(let r=0;r<3;r++){
  const {n,words}=maximal(9,r), all=Object.keys(words);
  console.log(r,n,all.length,all.filter(w=>[3,5,7,11,13,17,19].every(p=>marks(w,p)>0)));
  if(n===16) for(const w of all) if(ps.every(p=>marks(w,p)>0)){
    console.log(w,words[w],ps.reduce((x,p)=>x*BigInt(marks(w,p)),1n).toString());
  }
}
```

This refines the archive's [Zeckendorf adjacency test](https://github.com/eliottcassidy2000/math/blob/1e985a80bc144fab0babaa912de816cd0342fd6e/04-computation/lrc_zeckendorf_bridge_s451.py) by tracing all optimal continuations, uses the [named-start wheel principle](https://github.com/eliottcassidy2000/math/blob/d4f802fce6fa84191e75a085772203577752685c/research/gilbreath-physically-marked-starts-primorial-exponent.md) to retain the orientation-specific phase, and uses the [composite fence](https://github.com/eliottcassidy2000/math/commit/5c71a58c6a61507f296781cb53ea3a05b8b3cee4) idea to handle the holes of each selected shape. It gives a finite reduction and conditional sharpness, not proof that a 16-run occurs unconditionally.
