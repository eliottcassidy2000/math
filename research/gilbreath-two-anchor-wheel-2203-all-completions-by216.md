# Million-gap wheel 2203: exact common reset by216

Extend the finite [wheel2503 certificate](https://github.com/eliottcassidy2000/math/blob/b4a6c4bc55ae5fab574c8cba05977e90c6f354c1/research/gilbreath-two-anchor-wheel-2503-all-completions-by168.md). Same supplied indexed mod4 prime ending word and only the outer anchors3 and16,290,089, for 1,048,576 normalized half-gaps. No extra height, internal rank or unindexed prime/composite read.

- 97324 ambiguous ranks, 33166 initial blocks; first ambiguity rank 340058.
- All 2768 windows, 256 output sites with 256 right collar and both endpoints expanded until forced, coalesce by row 216; zero failed windows.
- Peak minimized graph width 12658, vertices 226336, edges 310098; worst width interval [967770,968288], reset 166.
- Independent earliest-chain reference reaches binary row 142; max envelope half-gap 119; leading wall entries remain1 to that reset. Thus earliest reference remains binary through216, and every completion agrees on row216. First possible discrepancy rank340058 is far beyond the preceding wall check.

Replay the exact NFA and reduction code from [3001](https://github.com/eliottcassidy2000/math/blob/a915abe5e83aebbb50c4436a05e11d2369a21efd/research/gilbreath-two-anchor-wheel-3001-bidirectional-nfa-language.md) with the following driver (guard50000):
```js
const z=setup(2203,halfGaps);
const W=256,T=256;let maxT=0,n=0;
for(let j=Math.max(0,z.first-T);j<z.N-T;j+=W){
 let l=j,h=Math.min(z.N,j+W+T);
 while(l>0&&z.E[l]!==z.L[l])l--;
 while(h<z.N&&z.E[h]!==z.L[h])h++;
 let q=run(z,l,h,T,50000,1);
 if(q.t<0)q=run(z,l,h,T,50000,1,true);
 if(q.t<0)throw Error('unresolved '+l);
 n++;maxT=Math.max(maxT,q.t);
}
console.log({n,maxT});
```
Reference and proof of finite coverage are as in the2503 note. The smaller output-window width is useful where uncertainty clusters; the required collar exceeds the maximum reset216. Since all global completions restrict to the local forced-endpoint languages, this checks every allowed completion of the supplied indexed word, not merely the actual prime tape.

The finite sufficient/necessary bracket is now [127,2203]. It remains a finite, supplied-indexed-word conditional certificate, not the infinite Gilbreath conjecture.
