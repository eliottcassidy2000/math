# Trusted span 292 lowers the cap-ten optimum from fifteen to twelve

**Finite exact theorem.** Fix the same oriented cap-ten inverse fiber as in [the fifteen-read theorem](https://github.com/eliottcassidy2000/math/blob/ea4f26387c0e41ac39b14646833f02797cb0d1b5/research/weil-gilbreath-cap-ten-minimum-fifteen-row-reads.md). Keep the wheel through 7 and add a trusted exact **span of 292**. Exactly **12** noiseless, named depth-three reads are needed. One bank, zero-based, is `1,10,12,14,16,19,26,28,31,34,38,42`. This is an all-tape certification on the wheel, not an assertion of actual prime adjacency.

For the lower bound each of 21 mismatch sets below has a nonreference witness at span 292, with all mismatches within that set. Any successful bank must hit them all. The replay exhausts the branches on an unhit set and rules out eleven reads. The upper replay verifies exactly two completions for the given bank. The tests prune a prefix only if the remaining half-gaps 1 through 5 cannot reach the exact span, a pinned local output is wrong, or the prefix has filled a prime wheel.

The same lower bound holds for adaptive noiseless queries of these row entries: as in [Erdős's accepting-path argument](https://github.com/eliottcassidy2000/math/blob/6b630148a4e92c2542c8a90390018fbfedcce6f5/research/erdos-gilbreath-sparse-row-pin-bracket.md), the two true tapes agree on the entire permitted query domain. Every tape agreeing with the reference along the accepting path follows that path. The queried locations must themselves form a valid bank. This argument is not applicable to [Shannon's noisy repair](https://github.com/eliottcassidy2000/math/blob/a51ecf3f123ec48ef038758e15846c360747ea57/research/shannon-gilbreath-frontier-one-wrong-read-three-checks.md), whose target explanation can give visibly different transcripts after errors. Also, the twelve-read bank here is **not** certified by a single threshold bit `span≥292`: a span-302 rival exists on the 7-wheel. The [19-wheel one-bit result](https://github.com/eliottcassidy2000/math/blob/c5ffb5c51e08a9aafb1d6db9c366bf2621492c0c/research/gilbreath-frontier-one-bit-span-and-noisy-endpoint.md) has a stronger wheel and far fewer omitted row coordinates.

```js
const pos=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292], B=[1,10,12,14,16,19,26,28,31,34,38,42];
const E=[[10],[1,2],[8,12],[14,18],[15,19],[16,18],[38,42],[41,42],[27,28,30],[31,37,39],[6,16,23,24],[23,24,25,26],[25,26,29,30],[31,32,35,36],[31,34,38,39],[32,33,34,35,36],[36,37,38,40,41],[6,16,20,24,25,26,27,29],[32,33,34,35,37,38,40,41],[4,9,11,13,14,15,23,25,26,27,28],[3,4,5,11,13,14,16,17,19,25,26,27,28]];
const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
const W=D(D(D(D(pos).map(x=>x/2))));
const P=[3,5,7], F=P.map(p=>(1<<p)-1);
function walk(allowed,exact){
 let n=0,bad=0,witness=null;
 function dfs(g,x,m,err){
  if(!exact&&witness)return;
  if(g.length===46){
   if(x<292)return;
   n++;bad+=+err;if(err)witness=x;
   return;
  }
  for(let a=1;a<=5;a++){
   const i=g.length-3,z=x+2*a,r=45-g.length;
   if(z+10*r<292||(exact&&z+2*r>292))continue;
   const diff=i>=0&&D(D(D([...g.slice(-3),a])))[0]!==W[i];
   if(diff&&!allowed.has(i))continue;
   const N=m.map((v,j)=>v|1<<(z%P[j]));
   if(N.some((v,j)=>v===F[j]))continue;
   g.push(a);dfs(g,z,N,err||diff);g.pop();
  }
 }
 dfs([],0,P.map(()=>1),false);return {n,bad,witness};
}
function cover(F,b){
 if(!F.length)return true;if(!b)return false;
 const e=F.reduce((a,x)=>x.length<a.length?x:a);
 return e.some(x=>cover(F.filter(f=>!f.includes(x)),b-1));
}
if(E.some(e=>walk(new Set(e),true).bad===0)||cover(E,11))
 throw Error("lower bound");
const holes=new Set(W.flatMap((_,i)=>B.includes(i)?[]:[i]));
const s=walk(holes,true);
if(s.n!==2||s.bad)throw Error("upper bound");
if(walk(holes,false).witness!==302)throw Error("threshold comparison");
```
