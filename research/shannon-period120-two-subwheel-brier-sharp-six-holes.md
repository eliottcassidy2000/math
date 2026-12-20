# Period 120 with different sign subwheels: six holes are sharp

The [strict self-dual period-120 theorem](https://github.com/eliottcassidy2000/math/blob/adb599e5624a65d80a92bf122587372565aa5661/research/shannon-riesel-period120-strict-self-dual-sharp-29-holes.md) uses only the even-order primes. Now allow the three odd-order primes 7,31,151 to serve *either* sign of the same coefficient (each at most one), and allow every even-order prime to serve both via the half-order phase shift. This subsumes every two-subwheel Brier covering using the primes of W(120); omitting a valid guard cannot help coverage.

**Exact theorem.** Maximum total coverage is **234/240**. At least six signed cells remain uncovered; the explicit certificate has 116 and 118, with uncovered phases (23,39,71,119) and (18,78). Thus 120 cannot be a two-subwheel Brier covering period using just its doubling primes, not merely a failure of strict self-duality.

## Normalization

Use CRT with dyadic row mod8 and grid of odd-axis coordinates u mod3, v mod5. The order-two pure guard fixes complementary parity halves on the two signs. The other pure dyadic guards of orders4 and8 preserve parity on sign reversal; each contributes only on one sheet beyond the order-two guard. If their effective rows overlap, move the order8 guard to a disjoint free row on the same sheet: its old row remains covered and its opposite-sign contribution was redundant. Thus no loss by assuming disjointness. Swapping sign and applying automorphisms of the binary residue tree reduces effective uncovered rows to two cases: [[7],[0,2,4,6]] if the higher pure guards both help the first sheet, or [[3,7],[2,4,6]] if split. The transformations preserve sibling phase swaps.

The even mixed guards of orders10 and30 (11 and331) can either help both signs beyond the order-two guard, or neither. Make both effective. They fill the entire pair of remaining parity halves in one v-column (three odd cells) and one singleton odd cell, respectively. Move the singleton off that column if needed, since an overlapping original choice contributes no extra useful coverage. On the CRT odd axis translations and invertible affine relabeling separately mod3 and mod5 preserve every allowed residue class; normalize the filled column to v=0 and singleton to (u,v)=(0,1). Thus **exactly 55 unfilled signed cells** remain in either row split.

All other guards range over the following choices on this finite board:
- odd b=0, choose a sign and one class mod its odd part d, hitting all free rows of that sign;
- b≥2, choose a sign (its other sign is redundant under the pure order-two guard), a dyadic coset mod2^b and an odd class mod d. CRT ensures every such choice is realizable.
The ten remaining guards are (p,b,d)=(7,0,3),(31,0,5),(151,0,15),(13,2,3),(241,3,3),(41,2,5),(61681,3,5),(61,2,15),(1321,2,15),(4562284561,3,15).

## Exact finite obstruction
Represent the 55 cells by a bitset. Recursively select the uncovered cell having the fewest available guard options. Any completion either covers it with one of those unused guard options or spends one of its allowed holes. Strip covered cells and mark the guard used. A safe prune is that the sum over unused guards of their maximum possible additional hits is less than the remaining target. Memoize (uncovered, available guards, remaining holes). At allowance 5 holes, both row splits fail, with 94037 and 24903 recursive calls. At allowance6 the first split has a solution. The certificate below is converted back to the exact 120-period residues, and directly verified, so the upper bound does not depend on search trust.

```js
const A=[{"p":"3","r":2,"b":1,"m":1,"plus":0,"minus":1},{"p":"7","r":3,"b":0,"m":3,"plus":null,"minus":1},{"p":"5","r":4,"b":2,"m":1,"plus":1,"minus":3},{"p":"31","r":5,"b":0,"m":5,"plus":null,"minus":2},{"p":"17","r":8,"b":3,"m":1,"plus":3,"minus":7},{"p":"11","r":10,"b":1,"m":5,"plus":5,"minus":0},{"p":"13","r":12,"b":2,"m":3,"plus":8,"minus":2},{"p":"151","r":15,"b":0,"m":15,"plus":null,"minus":9},{"p":"41","r":20,"b":2,"m":5,"plus":18,"minus":8},{"p":"241","r":24,"b":3,"m":3,"plus":7,"minus":19},{"p":"331","r":30,"b":1,"m":15,"plus":21,"minus":6},{"p":"61681","r":40,"b":3,"m":5,"plus":7,"minus":27},{"p":"61","r":60,"b":2,"m":15,"plus":26,"minus":56},{"p":"1321","r":60,"b":2,"m":15,"plus":14,"minus":44},{"p":"4562284561","r":120,"b":3,"m":15,"plus":63,"minus":3}];
let plus=[],minus=[];
for(let i=0;i<120;i++){if(!A.some(g=>g.plus!==null&&i%g.r===g.plus))plus.push(i);if(!A.some(g=>g.minus!==null&&i%g.r===g.minus))minus.push(i);}
for(let g of A){if(g.b===0){if(g.plus!==null&&g.minus!==null)throw Error("odd guard twice")}else if((g.plus+g.r/2)%g.r!==g.minus)throw Error("phase")}
if(String(plus)!=="23,39,71,119"||String(minus)!=="18,78")throw Error("coverage");
console.log({plus,minus,total:240-plus.length-minus.length});
```

### Lower-bound replay

```js
const notify=console.log;
function brier120Search(maxHoles=5){
let free=[[[7],[0,2,4,6]],[[3,7],[2,4,6]]],guards=[{p:7,b:0,m:3},{p:31,b:0,m:5},{p:151,b:0,m:15},{p:13,b:2,m:3},{p:241,b:3,m:3},{p:41,b:2,m:5},{p:61681,b:3,m:5},{p:61,b:2,m:15},{p:1321,b:2,m:15},{p:4562284561,b:3,m:15}];let z=[];
const pc=x=>{let n=0;while(x){x&=x-1n;n++}return n};
for(let rows of free){let cells=[];for(let s=0;s<2;s++)for(let r of rows[s])for(let u=0;u<3;u++)for(let v=1;v<5;v++)if(!(u===0&&v===1))cells.push({s,r,u,v});let W=(1n<<BigInt(cells.length))-1n,opts=guards.map(g=>{let M=new Map;for(let s=0;s<2;s++)for(let r of rows[s])for(let c=0;c<g.m;c++){let bits=0n;for(let i=0;i<cells.length;i++){let x=cells[i];if(x.s===s&&(g.b===0||x.r%(1<<g.b)===r%(1<<g.b))&&(g.m===3?x.u===c:g.m===5?x.v===c:x.u===c%3&&x.v===c%5))bits|=1n<<BigInt(i)}if(bits&&!M.has(bits))M.set(bits,{bits,s,r,c})}return [...M.values()]});
let U=(1<<guards.length)-1,byCell=cells.map((x,i)=>opts.flatMap((ls,j)=>ls.map(o=>[j,o]).filter(([j,o])=>o.bits>>BigInt(i)&1n))),memo=new Set, calls=0,maxDepth=0;
function rec(left,avail,path,skip){calls++;if(pc(left)<=skip)return path;if(!avail)return null;let key=left+":"+avail+":"+skip;if(memo.has(key))return null;let cap=0;for(let j=0;j<guards.length;j++)if(avail>>j&1){let m=0;for(let o of opts[j])m=Math.max(m,pc(left&o.bits));cap+=m}if(cap+skip<pc(left)){memo.add(key);return null}
let best=null,chosen=-1;for(let i=0;i<cells.length;i++)if(left>>BigInt(i)&1n){let cand=byCell[i].filter(([j,o])=>avail>>j&1);if(!best||cand.length<best.length){best=cand;chosen=i}}best.sort((a,b)=>pc(b[1].bits&left)-pc(a[1].bits&left));
for(let [j,o] of best){let r=rec(left&~o.bits,avail^(1<<j),path.concat([{...o,bits:o.bits.toString(),p:guards[j].p}]),skip);if(r)return r}if(skip>0){let r=rec(left&~(1n<<BigInt(chosen)),avail,path,skip-1);if(r)return r}memo.add(key);return null}
let r=rec(W,U,[],maxHoles);z.push({rows,cells:cells.length,optSizes:opts.map(x=>x.length),solution:r,calls,memo:memo.size});notify(z.at(-1));if(r)break}
return z}
let lower=brier120Search(5);
if(lower.length!==2||lower.some(x=>x.solution!==null))throw Error("lower bound");
console.log(lower);
```

## Structural consequence
Unlike the [one-signed exact factorial phase classification](https://github.com/eliottcassidy2000/math/blob/3976441fe20e8874c483f2f66614af68ec9b3a28/research/shannon-riesel-nested-wheel-exact-max-factorial-covers.md), the coupled two signs cannot be reduced to one uncovered dyadic row: their rows are complementary. But the same rooted-tree automorphism and CRT 3×5 grid reduce a huge phase space to two exact marked layouts. This is a concrete version of preserving only the marks that affect a joint cover. Compare the [CM three-direction overlap](https://github.com/eliottcassidy2000/math/blob/85f09c5bda9e2010d59b8fbbf29117d44e46863f/research/shannon-eisenstein-torsion-riesel-three-chart-126-overlap.md) and [24/80/112 paired-sheet DP](https://github.com/eliottcassidy2000/math/blob/770f9d3ac5c2ae2b13a8f031cff0853cabd968d8/research/shannon-riesel-critical-wheel-signed-brier-pareto.md). No conclusion about all Brier periods or all Riesel multipliers is claimed.
