# Three independent prime phase bits: sharp geometric span and eight distinct apices

2026-12-22. Extends [Hardy's actual two-bank product witness](https://github.com/eliottcassidy2000/math/blob/12bd79a2643f5cd3ac2c435a80c9c59b206f3153/research/hardy-gilbreath-independent-phase-product-actual-prime-cube.md) to the first three-bank template geometry. This is a finite-exact prime-tuple admissibility statement and finite consecutive-prime search, NOT an actual eight-tape prime realization.

## Exact local minimum

Use six ordered even offsets, first fixed at zero, with three distinct binary slots having two choices each, and the remaining two noninitial slots fixed. The toggles are assigned to primes 3,5,7 respectively. Each toggle changes its own prime's residue and preserves the other two. Require every tape to cover exactly p-1 residues modulo p for every p=3,5,7, with the unique missing residue controlled by just its own toggle. Thus every one of the eight tapes demands its own unique CRT phase mod105. Require all choices in a slot to lie strictly before every choice in the next slot.

The smallest possible maximum offset is **212**. There are exactly six named templates at 212 (assignment of prime to toggled slot is included; choices ordered within each slot). One example is

    0,12,18,{24,66},{90,120},{142,212}

with the toggles in order 5,7,3. No such template through maximum offset 214 has eight distinct half-gap apices. At **216** this becomes possible and there is exactly one attaining named template:

    0,{12,54},66,78,{100,170},{186,216}.

Here the prime assignments are 5,3,7. Varying the mod3 bit fastest, mod5 next, mod7 slowest, the unique allowed phases and apices are:

|Mask|Phase mod105|Apex|
|---:|---:|---:|
|0|1|5|
|1|71|2|
|2|43|6|
|3|8|19|
|4|31|10|
|5|101|17|
|6|73|21|
|7|38|4|

Prime-tuple admissibility follows already from even offsets and nonexhaustion at 3,5,7; any larger prime has more residues than six chosen offsets. This does not guarantee any particular tape is formed by consecutive primes.

## Replay of the sharp span

Work in half-offsets. Choice widths are positive multiples of (35,21,15) respectively (and not zero modulo the assigned prime). For each prime maintain two masks: 'own' residues of its two-choice slot, and 'others' residues of the other five slots. They must be disjoint, the latter occupies at most p-2 residues at any prefix, and their final union must be full. These conditions are necessary and sufficient. A partial schedule with b empty slots and missing prime types I must spend at least b+sum_{i in I} delta_i more half-offset units. Thus we can exhaust every remaining position and width with that elementary pruning only. The following code checks all templates with max half-offset <=Hmax; first entry in each slot is -1 for fixed or 0,1,2 for primes 3,5,7.

```js
function minPhase(Hmax=180){
const P=[3,5,7],Δ=[35,21,15],full=[7,31,127],best={H:Hmax+1,slots:[]};let nodes=0,total=0,distinct=0;
function dfs(slots,used,last,others,own){nodes++;let remain=6-slots.length,missing=3-used.toString(2).replaceAll('0','').length;
if(!remain){if(used===7&&others.every((a,i)=>(a|own[i])===full[i])){total++;let ap=[];for(let m=0;m<8;m++){let o=slots.map(([i,a,b])=>i>=0&&(m>>i&1)?b:a),g=o.slice(1).map((x,j)=>x-o[j]);while(g.length>1)g=g.slice(1).map((x,j)=>Math.abs(x-g[j]));ap.push(g[0])}if(new Set(ap).size===8){distinct++;best.slots=slots.slice();best.apices=ap;}}return;}
if(missing>remain)return;
for(let ty=-1;ty<3;ty++){
if(ty===-1?remain<=missing:used>>ty&1)continue;
let U=ty<0?used:used|1<<ty,need=remain-1;for(let i=0;i<3;i++)if(!(U>>i&1))need+=Δ[i];
for(let w=ty<0?0:Δ[ty];w<=best.H-2-last-need;w+=ty<0?best.H+1:Δ[ty]){
if(ty>=0&&w%P[ty]===0)continue;
for(let a=last+1;a+w+need<best.H;a++){
let O=others.slice(),W=own.slice(),pass=true;for(let i=0;i<3;i++){
let b=1<<(a%P[i]);if(i===ty){b|=1<<((a+w)%P[i]);if(b&O[i]){pass=false;break}W[i]=b}
else {if(b&W[i]){pass=false;break}O[i]|=b;if(O[i].toString(2).replaceAll('0','').length>P[i]-2){pass=false;break}}
}if(pass)dfs([...slots,[ty,a,a+w]],U,a+w,O,W)
}
}
}}
dfs([[-1,0,0]],0,0,[1,1,1],[0,0,0]);return {Hmax,best,nodes,total,distinct}}

for(const [H,total,distinct] of [[105,0,0],[106,6,0],[107,6,0],[108,7,1]]){
 const r=minPhase(H);if(r.total!==total||r.distinct!==distinct)throw Error("span certificate");
}
```

## Actual-prime search through 100,000,000

Independent of the span proof, I sieved every six-consecutive-prime window whose first prime is >=11 and last prime <=100,000,000. For each tape with exactly p-1 occupied residues in all three charts, enumerate all triples of distinct nonanchor positions that supply unique residues in their respective chart. Any valid product cube must occur within a single group keyed by these three named positions, the exact other offsets, and each varying offset modulo the product of the other primes (including parity). In a group, the missing/occupied residue pair for each chart assigns a consistent binary code. **No group has all eight codes**, even before requiring compatible actual option values and slot order. Finite scan only.

There were 52,944 qualifying marked incidences and 18,039 groups. Their counts by number of present codes were 17,408 (one), 609 (two), 21 (three), 1 (four), zero (five through eight). The four-code group is not claimed to extend to a legal complete cube.

The following literal replay constructs and checks the same groups (it additionally tests for a full compatible cube in the event all eight codes occur).

```js
function scan(N){
 const sieve=new Uint8Array(N+1);sieve[0]=sieve[1]=1;for(let p=2;p*p<=N;p++)if(!sieve[p])for(let j=p*p;j<=N;j+=p)sieve[j]=1;
 const P=[3,5,7], mult=[70,42,30], map=new Map();let w=[],good=0,groups=0,peak=0,candidate=null;
 function box(bank){if(bank.mask!==255)return null; // choose actual endpoint values recursively from code0 and search anchors 
 for(const x of bank.arr[0])for(const a of bank.arr[1])if(a[1]===x[1]&&a[2]===x[2])for(const b of bank.arr[2])if(b[0]===x[0]&&b[2]===x[2])for(const c of bank.arr[4])if(c[0]===x[0]&&c[1]===x[1]){
 let vals=[[x[0],a[0]],[x[1],b[1]],[x[2],c[2]]],res=[];for(let j=0;j<8;j++){let y=bank.arr[j].find(v=>v[0]===vals[0][j&1]&&v[1]===vals[1][(j>>1)&1]&&v[2]===vals[2][(j>>2)&1]);if(!y)break;res.push(y)}if(res.length===8)return res
 }return null}
 for(let p=11;p<=N;p+=2)if(!sieve[p]){w.push(p);if(w.length<6)continue;if(w.length>6)w.shift();let o=w.map(v=>v-w[0]);const counts=P.map(q=>{let a=Array(q).fill(0);for(let v of o)a[v%q]++;return a});if(counts.some((a,i)=>a.filter(x=>x).length!==P[i]-1))continue;
 const eligible=counts.map((a,i)=>o.map((v,j)=>j>0&&a[v%P[i]]===1?j:0).filter(j=>j));if(eligible.some(a=>!a.length))continue;
 for(let a of eligible[0])for(let b of eligible[1])if(b!==a)for(let c of eligible[2])if(c!==a&&c!==b){
 let ix=[a,b,c],key=ix.join('')+':'+o.map((v,j)=>ix.includes(j)?v%mult[ix.indexOf(j)]:v).join(','),bin=0;for(let i=0;i<3;i++){let q=P[i],v=o[ix[i]]%q,missing=counts[i].indexOf(0);if(v>missing)bin|=1<<i;}good++;
 let g=map.get(key);if(!g){g={mask:0,arr:Array.from({length:8},()=>[])};map.set(key,g);}
 let row=[o[a],o[b],o[c],w[0]];if(!g.arr[bin].some(x=>x[0]===row[0]&&x[1]===row[1]&&x[2]===row[2]))g.arr[bin].push(row);g.mask|=1<<bin;
 let pc=g.mask.toString(2).replaceAll('0','').length;if(pc>peak){peak=pc;candidate={key,g:JSON.parse(JSON.stringify(g))}}
 if(pc===8){let z=box(g);if(z)return {N,good,groups:map.size,peak,key,z}}
 }
 }let hist=Array(9).fill(0);for(let g of map.values())hist[g.mask.toString(2).replaceAll('0','').length]++;return {N,good,groups:map.size,peak,candidate,hist}}

const result=scan(100000000);
if(result.peak!==4 || result.good!==52944 || result.groups!==18039
   || String(result.hist)!=="0,17408,609,21,1,0,0,0,0")throw Error("prime scan");
```

## Three archived mechanisms

* [Minimal-span prime insertion obstruction through six](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/gilbreath-actual-minimal-span-insertion-obstructions-through-six.md) distinguishes a uniform modular lower bound from positive consecutive-prime realization; the span test above is likewise separate from the prime search.
* [A203069 unread-prime cluster packing](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/gauss_a203069_joint_residue_cluster_packing_20261213.md) keeps the entire allowed residue set, since pairwise feasibility can miss a joint obstruction. Here the three missing residues are named throughout the search.
* [October square-sum bounded-section contacts](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/square_sum_bounded_section_contacts_20261019.md) keeps fixed physical ports and their available interval separately from an abstract existence claim. The ordered-slot bounds here play that role: independent residue toggles do not automatically fit between their neighbors.

A full actual three-prime product cube remains open. No leading Gilbreath conjecture resolution.

## Later same-day closure of actual realization

Riemann found the first actual vertex and two-insertion bounds for all eight in [this note](https://github.com/eliottcassidy2000/math/blob/6b9eece10437666d8daceda3c2c36c237cfae4e7/research/riemann-gilbreath-216-span-prime-cube-two-insertion-realization.md). Cauchy then completed all eight zero-insertion vertices in [the actual full cube proof](https://github.com/eliottcassidy2000/math/blob/b90fc73e2294e4e3e4580a34f225f10a0378e316/research/cauchy-gilbreath-216-span-full-actual-three-phase-cube.md). Independent deterministic 64-bit primality replay agreed on all 1,616 interval positions (48 primes), so the earlier 100-million bound remains a finite search statement, but the full cube is no longer open. This makes 216 the sharp actual maximum span in the stated distinct-apex class. Gilbreath's leading wall remains open.
