# Near-top Gilbreath cycle walks at small cap, and two actual prime blocks

## Exact small-cap completion of the cycle chart

The [mod-3 cycle classification for H=2 mod 3](https://github.com/eliottcassidy2000/math/blob/3a33d3f41895cab2fd0fbd53559d8b8e3b4ebb2b/research/lagrange-gilbreath-near-top-cycle-walk-mod-three.md) and [repeat-cap gate for H=0 mod 3](https://github.com/eliottcassidy2000/abstract-structures/blob/f0d40dfe0c828532ea45c77bcdd9302c7d374c05/abstract-concepts/gilbreath-near-top-zero-mod-three-repeat-cap-gate.md) use cycle walks on 1,…,H,1. Among the walks passing the 3-wheel and having depth-n apex H−2, for any H≥5 with H not 1 mod 3 and n≥2, the exact smaller endpoint distance to {0,H} is
```
min(n−B, floor(H/2)−1[H even and n odd]),  B=largest power of 2 ≤ n−1.
```
This is the full cycle sector at small caps too, not a statement about the repeated-cap exception.

For any odd Lucas sum there is a contributing wrapped edge; reverse to treat its direction as H→1. Distance to H on the cycle is exactly the endpoint score, regardless of how far the walk wraps. A crossing at index i bounds the two scores by i and n−i; the submasks of n−1 give the best upper bound n−B as in the preceding papers. For even H the middle gap H/2 is the only gap with score H/2, and a walk of odd length on an even cycle cannot have the same endpoints.

For attainment use a single wrapped edge at i=B. Let E be the displayed score. Choose endpoint distances along the unwrapped arms in the interval [E,H−E], with parities i and n−i and respective length budgets i and n−i. If the interval has at least two integers, choose E or E+1: a budget of exactly E already has the correct parity for E. If the interval is the singleton H/2, n is even. When B has the wrong parity, use i=B+1, which is a submask (n−1 is odd); the other budget still suffices since B and n−B are even and H/2 is odd. Walk monotonically to these endpoints from the seam, padding either arm by two-step trips along an edge with both raw gaps nonzero modulo 3. The right arm can always use the 1–2 edge. The left arm can use (H−1)–(H−2) if H is divisible by 3 (a one-edge arm can be extended to three steps first), or H–(H−1) if H=2 mod 3. Thus no bounce at a gap divisible by 3 is needed. The first difference row is 1+(H−2) times the indicator at the single wrapped edge, with the 1 added at every site. The Lucas submask selects that edge. An independent finite-state calculation kept the current gap, cumulative mod-3 residue, and Lucas bit; all 1,298 pairs 5≤H≤36, 2≤n≤60 in these cap classes matched.

## Actual consecutive primes

Exhaust all consecutive prime windows above 5 through 100,000,000 and at each window use its **attained** half-gap cap H. For H divisible by 3, H≥6, the depth-2 through depth-9 counts at height H−2 are 75,169; 19,697; 4,388; 903; 268; 59; 13; 3. None exceeds the cycle-chart score above. At depth 10 there are none, and there are also none through the tested depth 25; the count at depth 10 is not by itself a later-depth exclusion for the attained-cap statistic.

At H=18, the unique depth-7 hit in this range has half-gaps (18,1,2,3,4,3,2,3), from 14,964,071 to 14,964,143. Its apex is 16. This is an actual consecutive block realizing the cap/depth pair, not the specific [admissible terminal-splice template](https://github.com/eliottcassidy2000/math/blob/cddf09d32e77b27ce5c19ff39786e229b4c719a7/research/cauchy-gilbreath-terminal-defect-next-to-top-wheel.md). A genuine depth-9 repeated-cap exception starts at 7,870,619 and ends at 7,870,739 with half-gaps (7,9,3,2,9,9,1,9,2,9) and apex 7; it does not beat the cycle score. Both entire prime blocks and triangles were also independently verified by division and direct differencing.

```js
function census(N,K){
 const odd=new Uint8Array((N>>>1)+1);
 for(let p=3;p*p<=N;p+=2)if(!odd[p>>>1])for(let m=p*p;m<=N;m+=2*p)odd[m>>>1]=1;
 let count=0;for(let p=7;p<=N;p+=2)if(!odd[p>>>1])count++;
 const primes=new Int32Array(count), g=new Uint16Array(count-1);
 let j=0;for(let p=7;p<=N;p+=2)if(!odd[p>>>1]){if(j)g[j-1]=(p-primes[j-1])/2;primes[j++]=p;}
 const row=g.slice(),high=g.slice(), counts=[],best=[],cross=[],target=[];
 for(let n=1;n<=K;n++){
   let c=0, top=null, cros=0, ct=0;
   for(let i=0;i<g.length-n;i++){
    row[i]=Math.abs(row[i]-row[i+1]);high[i]=Math.max(high[i],g[i+n]);
    const H=high[i];if(H<6||H%3||n<2||row[i]!==H-2) continue;
    c++;const score=Math.min(g[i],H-g[i],g[i+n],H-g[i+n]);
    const pack=()=>({n,H,score,first:primes[i],last:primes[i+n+1],gap:[...g.slice(i,i+n+1)]});
    if(!top||score>top.score)top=pack();
    if(score>n-2**Math.floor(Math.log2(n-1))){cros++;if(cros===1)cross.push(pack());}
    if(H===18){ct++;if(ct===1&&n>=6)target.push(pack());}
   }
   counts.push([n,c,cros,ct]);if(top)best.push(top);
 }
 return {count,counts,best,cross,target};
}
console.log(JSON.stringify(census(100000000,25)));
```
