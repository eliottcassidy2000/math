# Sparse shift plus a ragged high block pushes the rooted fence to 8,517,121

Use exactly [Sophie’s prime prefix through 151,420,231](https://github.com/eliottcassidy2000/math/blob/2b1c90191df149dcf4e0fc7d21461b2e31daa854/research/gilbreath-prime2-sparse-shifts-tail-cutoff-8516016.md), containing 8,519,679 half-gaps from prime 3. The prefix forces **737 odd drivers at depth 8,517,121 or later**, for every later right edge, including arbitrary positive-integer completions. This is 1,105 deeper than the single-block statistic. It protects every earlier driver of height at most 738 from opening a hole. At the very next depth the minimum of this particular 512-lane certificate is 736; that is not a counterexample to a stronger true tail bound.

Take difference order D=8,517,120, leaving 2,559 parity bits. The [ragged-block certificate](https://github.com/eliottcassidy2000/math/blob/cc16d60bd620cfceb0e4ab8657574190f290ffbb/research/gilbreath-ragged-eighth-pascal-block-permanent-anchor.md) retains four complete 512-blocks and the observed prefix of a fifth. As in the atlas [full-conductor coupling](https://github.com/eliottcassidy2000/abstract-structures/blob/main/translations/gilbreath/full-conductor-curried-read-width.md), keep the high address phase shared across the lanes. The same argument using width 1,024 with two complete blocks plus a prefix after D=8,516,608 reaches 8,516,650, so increasing width alone is not the mechanism.

When asking for a cutoff at D+t, an odd driver in low lane u can be free only if its high index v satisfies vP+u<t. Thus the first max(0,ceil((t−u)/P)) unshifted columns are free **in that lane only**. Price all other columns with weight one. The small-cut case t=1 makes only the v=0 column in lane 0 free. This prunes a named position rather than removing the entire lane. Sum the per-lane costs and minimize over the common phase and alignment. Modulo 8 is sufficient for the four- and five-block windows under the [one-boundary column relaxation](https://github.com/eliottcassidy2000/math/blob/f99ad96caf38081f63f8b14036f90e7718ae42f3/research/gilbreath-deep-three-block-pascal-and-finite-phase-lemma.md). Composing differences returns these counts at physical depths D+vP+u, not in an auxiliary shifted clock.

## Exact replay

```js
const N=8519679,X=151420231,D=8517120,P=512;
const z=new Uint8Array((X>>4)+1),b=new Uint8Array(N),mark=x=>z[x>>4]&(1<<((x>>1)&7));
for(let p=3;p*p<=X;p+=2)if(!mark(p))for(let v=p*p;v<=X;v+=2*p)z[v>>4]|=1<<((v>>1)&7);
let n=0,last=3;
for(let p=5;p<=X&&n<N;p+=2)if(!mark(p)){b[n++]=((p-last)>>1)&1;last=p;}
if(n!==N||last!==X)throw Error("anchor");
const g=new Uint8Array(N-D);
for(let j=D;;j=(j-1)&D){
 for(let i=0;i<g.length;i++)g[g.length-1-i]^=b[i+j];
 if(j===0)break;
}
function cost(J,h,k){
 const all=(1<<J)-1,left=(1<<Math.min(J,8-h))-1, right=all^left;
 const pats=Array.from({length:8},(_,v)=>{
   let x=0;for(let i=0;i<J;i++)if((((h+i)%8)&v)===v)x|=1<<i;return x;});
 let d=new Uint8Array(1<<J).fill(100);d[0]=0;
 const add=(u,c)=>{const old=d.slice();for(let i=0;i<d.length;i++)d[i]=Math.min(old[i],old[i^u]+c);};
 for(const u of new Set([...pats,...pats.map(x=>x&left),...pats.map(x=>x&right)]))add(u,1);
 for(let i=0;i<k;i++)add(pats[i],0);
 return d;
}
const C=Array.from({length:2},(_,j)=>Array.from({length:8},(_,h)=>[cost(j+4,h,0),cost(j+4,h,1)]));
let best=[Infinity,Infinity];
for(let s=0;s<P;s++){
 const A=new Uint8Array(P);
 for(let i=0;i<P;i++)for(let j=0;j<5;j++)A[i]|=(g[s+i+j*P]??0)<<j;
 for(let k=1;k<P;k*=2)for(let i=0;i<P;i++)if(i&k)A[i]^=A[i^k];
 const r=P-1-s;
 for(let h=0;h<8;h++)for(let t=1;t<=2;t++){
   let v=0;for(let u=0;u<P;u++){const j=Number(u<r);v+=C[j][h][Number(u<t)][A[u]&((1<<(j+4))-1)];}
   best[t-1]=Math.min(best[t-1],v);
 }
}
if(best.join()!=="737,736")throw Error(best.join());
```

The 738 cap has to be justified separately wherever it is used. This result still does not give an unrestricted bound on hotter or later drivers or on the actual next prime gap.
