# Thirteen raw incidences are necessary and sufficient on five Pascal sites

Fix the twelve-coordinate Pascal plateau and one silently wrong report. A pooled read is XOR on any nonempty subset of the five raw positions {1,2,3,4,12}; it is charged the number of raw positions used. The bank is adaptive, may make at most six reads on a branch, and may not repeat a physical pool. The decision is to accept the actual four-toggle word and reject each weight-at-most-three alternative. The exact minimum worst-branch charge is **13**, strengthening [Weil's 14-incidence upper bound](https://github.com/eliottcassidy2000/math/blob/f0f29c2934aac4daf3597d1e14da79a56a9a4f3b/research/weil-gilbreath-six-pools-five-raw-sites-sharp-arity.md) in that identical five-site model. The tree also uses no pool of arity five. The separate seven-fixed-pool optimum over arbitrary sites is [15 incidences](https://github.com/eliottcassidy2000/math/blob/1b823cb72c074b02bb54f72ca645ebd487597eeb/research/erdos-gilbreath-hamming-bank-minimum-raw-incidence.md).

The original clock sends a toggle displacement to the raw displacement via the lower-triangular Pascal matrix. The query pullback is its transpose. In a transposed-clock experiment the optimum is ten on these sites, but it is not the result for the original clock; this edition corrects that orientation. The raw differences of the 299 bad words project to 26 signatures on these five sites. Projection is exact since it preserves every possible answer. At each node list signatures consistent with zero or one lies already spent. Also track whether the reference has zero or one lies remaining; if the transcript has already excluded it, reject immediately. Exhaust every unused nonempty pool of affordable size. A pool succeeds only if both answers allow successful continuation, with its fan-in deducted and its mask removed. This is a complete induction on remaining depth. Memoize only failed states, which remain failed at a smaller remaining incidence budget. The small pruning condition in the code is safe: if a bad signature has no lie spent and the reference still has a lie, a single reply cannot separate them.

The exact search rejects budget 12 after 944,662 visits, including pools of fan-in five. It accepts 13 with the tree below; independent replay checks every one of 2,100 tape/lie placements. No global lower bound is claimed when the seven other raw locations may be queried.

```js
const solve = (bud,cap=5)=>{
const W=x=>{let k=0;while(x){x&=x-1;k++}return k}, A=2062;
const dual=x=>{let y=0;for(let i=0;i<12;i++)for(let j=i;j<12;j++)if((i&j)===i&&(x>>j&1))y^=1<<i;return y};
const lift=x=>(x&15)|((x&16)<<7);
const X=[...new Set(Array.from({length:4096},(_,x)=>x).filter(x=>W(x)<=3).map(x=>[1,2,4,8,2048].reduce((v,q,i)=>v|((W(dual(q)&(x^A))&1)<<i),0)))];
const P=Array.from({length:31},(_,j)=>j+1).filter(q=>W(q)<=cap).sort((a,b)=>W(a)-W(b)||a-b);
const Q=P.map(q=>X.reduce((s,x,i)=>s|((W(q&x)&1)<<i),0)), U=2**X.length-1;
const memo=new Map();let nodes=0;
function f(Z,O,g,k,used,b){++nodes;if(!g)return -1;if(!(Z|O))return -2;if(k===0||b===0||((!Z||g===1)?1:2)>b)return 0;
const key=[Z,O,g,k,used].join(",");if((memo.get(key)??-1)>=b)return 0;
for(let i=0;i<Q.length;i++){const u=1<<i,c=W(P[i]);if((used&u)||c>b)continue;const m=Q[i];
const l=f(Z&~m,(O&~m)|(Z&m),g,k-1,used|u,b-c);if(!l)continue;
const r=f(Z&m,(O&m)|(Z&~m),g>>1,k-1,used|u,b-c);if(r)return [lift(P[i]),l,r];
}memo.set(key,b);return 0;
}const tree=f(U,0,2,6,0,bud);return {tree,nodes,data:X.length};
};
const tree = [2048,[3,[15,[2056,[4,-2,[5,-2,-1]],[8,[2052,-2,-1],-1]],[4,[12,[11,-2,-1],-1],-1]],[2,[8,[7,[2061,-2,-1],-1],-1],-1]],[2,[8,[5,[2050,[2056,-2,-1],-1],-1],-1],-1]];
const low=solve(12);
if(low.tree || low.nodes!==944662 || low.data!==26 || !solve(13,4).tree)
  throw Error("minimax");
const W=x=>{let n=0;while(x){x&=x-1;n++}return n}, A=2062;
const dual=x=>{let y=0;for(let i=0;i<12;i++)for(let j=i;j<12;j++)
 if((i&j)===i&&(x>>j&1))y^=1<<i;return y;};
let runs=0,peak=0;
for(let x=0;x<4096;x++) if(x===A||W(x)<=3) for(let lie=0;lie<=6;lie++){
 let u=tree,k=0,c=0;const used=new Set();
 while(Array.isArray(u)){
   const [q,y,z]=u;
   if(used.has(q)||(q&~2063)||W(q)>4) throw Error(q);
   used.add(q);c+=W(q);
   u=((W(dual(q)&(x^A))&1)^(++k===lie))?z:y;
 }
 if(u!==(x===A?-2:-1)||k>6)throw Error([x,lie]);
 runs++;peak=Math.max(peak,c);
}
if(runs!==2100||peak!==13)throw Error([runs,peak]);
```

This is a finite parity diagnostic, not a prime adjacency result or a proof of Gilbreath.
