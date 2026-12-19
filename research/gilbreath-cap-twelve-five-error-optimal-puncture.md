# Forty-one binary row reads are necessary and sufficient to correct five errors

Work with [Euler's depth-109 binary code](https://github.com/eliottcassidy2000/math/blob/937228ee61823f4d97df02a5b5cea7903a78aa18/research/euler-cap-twelve-best-error-correcting-depth.md) on the 32 admissible longest cap-twelve patterns. All positions are zero-based.

**Exactly 41 of the 55 row cells are necessary and sufficient to correct five arbitrary row-cell errors.** There are 153 optimal banks, nine fixed by reflection. Their intersection is the following 17 mandatory taps:

    0, 16, 17, 19, 21, 22, 23, 25, 27, 29, 31, 32, 33, 35, 37, 38, 54

Every valid bank, even one using more than 41 cells, needs at least 163 distinct prime residues when its named row taps are evaluated by their individual Lucas stencils. Only source positions 1 and 163 can be omitted, and they can both be omitted by one optimal bank. Among optimal banks 1 uses 163 distinct source positions, 24 use 164, and 128 use all 165. This is a footprint for individual named stencil evaluations, not a lower bound on every conceivable direct-prime decoder. With errors instead on the **source residues**, the full 165-bit tape has minimum distance just 3 (four nearest pairs); it guarantees correction of only one such error. The two noise models must not be interchanged.

## Exact replay and argument

Start with the 32 wheel runs as in Euler's note and call their arrays A.values(). For a pair of codewords with differing-position set P, a bank must take at least eleven coordinates from P. Accordingly each pair already at distance eleven forces its entire support. Remove these mandatory sites and reduce every pair's demand by its number of forced positions. A requirement is redundant whenever a smaller support already needs at least as many reads.

The search branches at the position of the r-th chosen point in one unmet support of residual demand r. It fixes earlier choices in that support and leaves every point beyond the chosen site undecided. This partitions completions uniquely. A support with as many sites left as its demand forces all of them. The sum of residual demands over disjoint supports is a lower bound for further reads; greedily finding a disjoint subfamily is safe, even if it is not the best lower bound. Exhausting the search at 24 free taps yields 153 solutions, every one using all 24. That simultaneously certifies that 23 cannot work.

~~~js
const A0=[...A.values()], O=Array.from({length:111},(_,i)=>i).filter(i=>(i&110)===i);
const T=A0.map(w=>w.map(x=>(x>>1)&1));
const W=T.map(w=>Array.from({length:55},(_,i)=>O.reduce((b,j)=>b^w[i+j],0)));
const diffs=R=>R.flatMap((u,i)=>R.slice(0,i).map(v=>u.flatMap((b,j)=>b!==v[j]?[j]:[])));
const P=diffs(W), force=[...new Set(P.filter(s=>s.length===11).flat())];
const free=Array.from({length:55},(_,i)=>i).filter(i=>!force.includes(i));
const bit=new Map(free.map((x,i)=>[x,1n<<BigInt(i)])), mult=new Map();
for(const p of P){
 let s=0n,r=11;
 for(const x of p){if(bit.has(x))s|=bit.get(x);else r--;}
 if(r>0) mult.set(s,Math.max(mult.get(s)??0,r));
}
const raw=[...mult], C=raw.filter(([s,r])=>!raw.some(([t,e])=>t!==s&&e>=r&&(s&t)===t));
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const F=(1n<<BigInt(free.length))-1n, WIN=[];
function dfs(chosen,dead,n) {
 if(n>24)return;
 const U=F^(chosen|dead), a=[];
 let forced=0n;
 for(const [s,r] of C){
  const need=r-pc(s&chosen);if(need<=0)continue;
  const set=s&U,len=pc(set);if(len<need)return;
  if(len===need)forced|=set;
  a.push([set,need,len]);
 }
 if(forced){dfs(chosen|forced,dead,n+pc(forced));return;}
 if(!a.length){WIN.push(chosen);return;}
 a.sort((x,y)=>y[1]-x[1] || (x[2]-x[1])-(y[2]-y[1]) || x[2]-y[2]);
 let used=0n,lb=0;
 for(const [s,r] of a)if(!(s&used)){used|=s;lb+=r;}
 if(n+lb>24)return;
 let s=0n,R=0,score=Infinity;
 for(const [t,r,l] of a){
  let c=1;for(let j=1;j<=r;j++)c=c*(l+1-j)/j;
  if(c<score)[s,R,score]=[t,r,c];
 }
 function choose(t,r,yes,no,left){
  if(!r){dfs(chosen|yes,dead|no,n+R);return;}
  if(left<r)return;
  const x=t&-t;
  choose(t^x,r-1,yes|x,no,left-1);
  if(n+R<=24)choose(t^x,r,yes,no|x,left-1);
 }
 choose(s,R,0n,0n,pc(s));
}
dfs(0n,0n,0);
const banks=WIN.map(w=>[...force,...free.filter(x=>w&bit.get(x))]);
const hist={}, fixed=banks.filter(J=>J.every(i=>J.includes(54-i))).length;
for(const J of banks){
 const k=new Set(J.flatMap(i=>O.map(o=>i+o))).size;hist[k]=(hist[k]??0)+1;
 if(J.length!==41||P.some(p=>p.filter(i=>J.includes(i)).length<11))throw Error("bad bank");
}
const skip=V=>{
 const S=new Set(V.flatMap(v=>O.flatMap(o=>v-o>=0&&v-o<55?[v-o]:[])));
 return P.every(p=>p.filter(i=>!S.has(i)).length>=11);
};
const singles=Array.from({length:165},(_,i)=>i).filter(i=>skip([i]));
const rawDistances=diffs(T).map(s=>s.length);
if(force.length!==17||banks.length!==153||new Set(WIN).size!==153||fixed!==9
 ||JSON.stringify(hist)!=='{"163":1,"164":24,"165":128}'
 ||singles.join()!=="1,163"||!skip(singles)
 ||Math.min(...rawDistances)!==3||rawDistances.filter(d=>d===3).length!==4)
 throw Error("bad census");
~~~

The source-check proof is monotone: to omit a prime position we must discard **every** row tap whose Lucas stencil touches it. Taking all other row taps is the most permissive test. The census permits only the two positions noted, so 163 is sharp. These are finite coding theorems on the certified 32 admissible shapes. They neither assert actual consecutive-prime realization nor solve a Rule 30 prize.
