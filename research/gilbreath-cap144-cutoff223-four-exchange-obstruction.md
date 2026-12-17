# Lowering the pinned cap-144 cutoff below 223 needs at least six replacements

The [223-cutoff optimal 40-guard bank](https://github.com/eliottcassidy2000/math/blob/2a70d67f99ad04f77cd3d9b64c03e3ef95a3c444/research/gilbreath-cap144-optimal-40-guard-cutoff-223-and-rigidity.md) already excludes all repairs removing the 223 guard together with at most two others. The next size is also impossible: all **9,139** choices of 223 together with three other removals fail with replacement primes at most 211. The exact search has **48,507** residual nodes. The five-removal shell also fails: all **82,251** choices of 223 plus four others were exhausted, in **909,414** residual nodes. Thus any smaller-cutoff optimum differs from this pinned bank in at least six guard choices. This does not settle the unrestricted cutoff.

The pruning adds the top k individual marginal gains of still legal replacement actions. It deliberately allows the same prime to contribute twice to that upper bound and gives full credit to overlaps. This can only overestimate capacity, so it is safe. The exact residual recursion restores both constraints: choose a least-supported actual site and test its unique possible residue at each available prime; once selected, reserve that prime and remove precisely its covered sites. At the last guard, reject every residue that does not cover the entire remainder. Singletons are allowed under the stated cutoff.

This is the [weighted overlap principle](https://github.com/eliottcassidy2000/abstract-structures/blob/bb53d871383d8ffd333d98ccc75a50fcae95a5da/abstract-concepts/weighted-guard-slack-charges-overlap-exactly.md) with the loose price calculation on the cheap side and the full marked union on the definitive side. No consecutive-prime occurrence is asserted.

## Exact replay

```js
const W=[0,12,18,36,90,162,227,257,305,323,335,341], F=[[3,1],[5,4],[7,2]], H=341;
const promo=[[11,6],[13,7],[17,15],[19,7],[23,11],[29,27],[31,6],[37,4],[41,19],[43,38],[47,16],[53,47],[59,23],[61,3],[67,21],[71,42],[79,53],[89,35]];
const pairs=[[127,4],[149,96],[197,123],[107,58],[73,27],[83,37],[199,77],[109,71],[101,5],[157,95],[113,108],[97,48],[191,75],[173,87],[139,19],[223,8],[151,92],[181,146],[131,16],[103,85],[163,62],[193,122]];
const bank=[...promo,...pairs];
const X=Array.from({length:H+1},(_,i)=>i).filter(i=>!W.includes(i)&&!F.some(([p,r])=>i%p===r));
const isp=p=>{if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true};
const legal=(p,r)=>W.every(w=>w%p!==r);
const left=X.filter(i=>!promo.some(([p,r])=>i%p===r));
const hit=pairs.map(([p,r])=>left.filter(x=>x%p===r));
if(bank.length!==40||new Set(bank.map(([p])=>p)).size!==40||Math.max(...bank.map(([p])=>p))!==223||
  ![...F,...bank].every(([p,r])=>isp(p)&&legal(p,r))||X.length!==145||left.length!==44||
  hit.some(a=>a.length!==2)||new Set(hit.flat()).size!==44)throw Error("invalid bank");
const P=Array.from({length:212},(_,p)=>p).filter(p=>p>7&&isp(p));
const must=bank.findIndex(([p])=>p===223);

const as=bank.map(([p,h])=>X.reduce((m,x,i)=>x%p===h?m|(1n<<BigInt(i)):m,0n)),full=(1n<<BigInt(X.length))-1n;
const opts=P.flatMap(p=>Array.from({length:p},(_,r)=>r).filter(r=>legal(p,r)).map(r=>({p,r,m:X.reduce((m,x,i)=>x%p===r?m|(1n<<BigInt(i)):m,0n)})).filter(a=>a.m));
const bits=X.map((_,i)=>1n<<BigInt(i)),I=bits.map(b=>opts.filter(a=>a.m&b));const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
for(const K of [4,5]){
let total=0,nodes=0,hist={},solution=null;
const D=[must];
function scan(start){
 if(D.length<K){for(let j=start;j<40&&!solution;j++)if(j!==must){D.push(j);scan(j+1);D.pop();}return;}
 const drop=new Set(D),used=new Set();let u=0n;
 for(let b=0;b<40;b++)if(!drop.has(b)){used.add(bank[b][0]);u|=as[b];}
 u=full^u;const cand=opts.filter(a=>!used.has(a.p)&&a.m&u).map(a=>({...a,m:a.m&u}));const rows=bits.map(b=>cand.filter(a=>a.m&b));const stack=[];total++;hist[pop(u)]=(hist[pop(u)]??0)+1;
 function go(v,n){nodes++;if(!v)return true;if(!n)return false;
  const max=pop(v);let gains=cand.filter(a=>!used.has(a.p)).map(a=>pop(a.m&v)).sort((a,b)=>b-a);if(gains.slice(0,n).reduce((s,g)=>s+g,0)<max)return false;
  let r=null;for(let q=0;q<bits.length;q++)if(bits[q]&v){const c=rows[q].filter(a=>!used.has(a.p)&&(n>1||!(v&~a.m)));if(r===null||c.length<r.length)r=c;if(!c.length)break;}
  for(const a of r){used.add(a.p);stack.push(a);if(go(v&~a.m,n-1))return true;stack.pop();used.delete(a.p);}return false;
 }
 if(go(u,K))solution={drop:[...drop].map(i=>bank[i]),add:stack.map(a=>[a.p,a.r])};
}
scan(0);
const want=K===4?[9139,48507]:[82251,909414];
if(total!==want[0]||nodes!==want[1]||solution)throw Error(JSON.stringify({total,nodes,hist,solution}));
}

```
