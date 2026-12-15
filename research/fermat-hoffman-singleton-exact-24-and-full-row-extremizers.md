# Independent replay of the exact 24-read Hoffman–Singleton guard

[Ramanujan](https://github.com/eliottcassidy2000/math/blob/62251a5dee350f563cc9ea2818bce1aaa83332f1/research/ramanujan_hoffman_singleton_exact_twenty_four_observed_reads.md) and [Riemann](https://github.com/eliottcassidy2000/math/blob/70f635af1a69c298b63dafaa00754fa5495deca8/research/hoffman-singleton-ferrers-observer-exact-twenty-four.md) independently close the optimum. This replay uses the [analytic two-full-pentagon screen](https://github.com/eliottcassidy2000/math/blob/e09fef9661ca870adae2774a00ffbbd6164bdacf/research/hoffman-singleton-ferrers-two-full-pentagons-wall.md) and an orbit walk on the 25-bit deleted masks, rather than evaluating all 1,000 affine images of every mask. This is the 50-slot hidden-color guard, not the six imposed pins or any geometric sextic claim.

At size 27 use shore swap and write the shore sizes as (25−r,r+2), 0≤r≤11. The prior [unreduced small-shore census](https://github.com/eliottcassidy2000/math/blob/90eba789c9647f18d5b273127726568cc44ff7d8/research/ramanujan_hoffman_singleton_nine_per_shore_necessary.md) covers r≤6. Weighting the reduced orbit counts by the orbit sizes reproduces, for r=4,5,6, its pair-compatible totals 250, 8250, 75250 and its nonagon-surviving totals 0, 6000, 45000. Here are the reduced counts for the remaining cases:
```
kept shores  P-mask reps after screen  no C6  no C6/C9  no C6/C9/C12
18+9          458                      201    140       0
17+10        1092                      132     67       0
16+11        2103                       16      0       0
15+12        3399                      574    455       0
14+13        4635                      784    525       0
```
Counts sum the individual Q completions over one representative per deleted-P orbit. They are neither labeled counts nor full graph-orbit counts. In particular none of the 27-site remainders is hereditary-safe. All-unchanged answers force a fixed forbidden-cycle transversal, and one whole shore plus one opposite vertex is safe (its five attachments are bridges), giving exactly 24.

## A classification at 26 in the full-row regime

There is also a purely analytic structure theorem for the known optimum: **if a safe 26-site remainder contains two full pentagons on one shore, it is the whole shore plus one opposite vertex.** Indeed ≥3 full pentagons permit at most one opposite vertex by the two-row route criterion, forcing this shape. With exactly two full pentagons there must instead be 22+4 or 21+5 sites (counts per named shore), since there are between one and four sites in each of the three partially kept pentagons and at most one opposite vertex from each of the five rows.

For four or five opposite sites, the two lists of attachments in the full rows must each be distinct. If two first-row labels coincide, their second-row labels must be adjacent. Each other first-row label must neighbor the repeated label, since no label can be adjacent to both members of an adjacent pair on a pentagon. Their second-row labels must all equal the unique label not adjacent to either member of that pair. Take two such remaining sites: their first labels are equal or are the two neighbors of the repeated label (distance two), and their second labels are equal, violating the pair criterion. Thus both projections are injective. With four sites they are complementary induced paths on four vertices; the map extends to a pentagon-to-complement map by adding the missing vertex at the endpoints. With five sites this extension is automatic. In both cases the attachment labels are related by v=±2u+β. Hence the opposite labels d(c) are affine in c on the retained sites, and the five attachment slopes are 0,±1,±2. Exactly one of the slope-±1 rows is full. Its other slope-±1 companion misses at most one site in 22+4 and at most two in 21+5. It still retains at least three distinct attachments, of which two are adjacent; those same two attachments are adjacent in the full companion. The resulting pair of length-three routes is an induced hexagon. This classifies the full-row regime, **not all** optimal 26-site remainders.

## Replay

The five P generators act by a-translation, a-doubling, b-translation, b-negation, and b-shear by a. In general P(a,b)↦P(sa+t, εb+ka+u) is paired with Q(c,d)↦Q(c',εd+u+tc') where c'=(εc−k)/s. It preserves precisely the cross equation d=b+ac and each internal pentagon graph. A queue marks each 25-bit deleted-mask orbit once. The initial pair screen excludes only actual hexagons; while extending Q, the incidence list checks any newly completed higher-Q hexagon. Longer-cycle DFS extends induced paths with smallest vertex fixed and only accepts a chord back to that start as closure. It checks lengths up to the designated cap. The optimization is computational, not a theorem about hypothetical larger Moore graphs.

```js
const n=50,V=Array.from({length:n},()=>[]),add=(a,b)=>{if(!V[a].includes(b)){V[a].push(b);V[b].push(a)}};
for(let a=0;a<5;a++)for(let b=0;b<5;b++){add(5*a+b,5*a+(b+1)%5);add(25+5*a+b,25+5*a+(b+2)%5);for(let c=0;c<5;c++)add(5*a+b,25+5*c+(b+a*c)%5);}
const by=Array.from({length:25},()=>Array.from({length:25},()=>[])),C=new Map();
for(let a=0;a<n;a++){let x=[a];function dfs(){
 let s=x.at(-1);if(x.length===6){if(V[s].includes(a)&&x[1]<s){let p=0,q=0;for(let j of x)if(j<25)p|=1<<j;else q|=1<<(j-25);if(!C.has(q))C.set(q,new Set());C.get(q).add(p);let b=q&(q-1);if(b&&!(b&(b-1)))by[31-Math.clz32(q&-q)][31-Math.clz32(q)].push(p);}return;}
 for(let j of V[s])if(j>a&&!x.includes(j)){x.push(j);dfs();x.pop();}
}dfs();}
const byQ=new Map([...C].map(([q,p])=>[q,[...p]]));
if([...byQ.values()].reduce((s,v)=>s+v.length,0)!==5250)throw Error("hexagon bank");
const adj=V.map(vs=>[vs.filter(e=>e<25).reduce((s,j)=>s|(1<<j),0),vs.filter(e=>e>=25).reduce((s,j)=>s|(1<<(j-25)),0)]);
const pop=x=>{let a=0;for(;x;x&=x-1)a++;return a};
function test(P,Q,cap){
 function alive(u){return u<25?(P>>u)&1:(Q>>(u-25))&1}
 for(let s=0;s<50;s++)if(alive(s)){
  const low=s<25?1<<s:0,high=s>=25?1<<(s-25):0;
  function walk(v,dep,A,B){
   if(dep>=cap)return false;
   const vl=v<25?1<<v:0,vh=v>=25?1<<(v-25):0;
   for(const u of V[v])if(u>s&&alive(u)){
    const l=u<25?1<<u:0,h=u>=25?1<<(u-25):0;if((l&A)||(h&B))continue;
    const na=adj[u][0]&A&~vl,nb=adj[u][1]&B&~vh;
    if(na===low&&nb===high&&dep>=5&&((dep+1)%3===0))return true;
    else if(!na&&!nb&&walk(u,dep+1,A|l,B|h))return true;
   }return false;
  }
  if(walk(s,1,low,high))return true;
 }
 return false;
}
function census(r){
 const want=r+2,counts=[0,0,0,0,0], M=(1<<25)-1;let witness=null,failed=null;
 function process(del){
  let full=0;for(let a=0;a<5;a++)if(!((del>>(5*a))&31))full++;if(full>=2)return;
  if(!orbitRepresentative(del))return; reps++;

  let B=new Uint32Array(25);for(let i=0;i<25;i++)for(let j=i+1;j<25;j++)if(by[i][j].every(p=>p&del))B[i]|=1<<j;

  const active=Array.from({length:25},()=>[]);for(const [q,L] of byQ){if(pop(q)>=3&&L.some(p=>!(p&del)))active[31-Math.clz32(q)].push(q);}
  function rec(k,W,Q){
   if(k===want){
    counts[1]++;const P=M^del;
    if(test(P,Q,9))return;counts[2]++;
    if(test(P,Q,12))return;counts[3]++;
    if(test(P,Q,27))return;counts[4]++; witness=[P,Q];
    return;
   }
   while(W){if(k+pop(W)<want)return;let b=W&-W,i=31-Math.clz32(b);W^=b;let R=Q|b;
    if(!active[i].some(c=>(R&c)===c))rec(k+1,W&B[i],R);
   }
  }
  rec(0,M,0);
 }
 function gen(a,k,mask){if(!k){process(mask);return}for(let j=a;j<=25-k;j++)gen(j+1,k-1,mask|(1<<j));}
 gen(0,r,0);return [r,reps,counts,witness];
}const G=[(a,b)=>[(a+1)%5,b],(a,b)=>[2*a%5,b],(a,b)=>[a,(b+1)%5],(a,b)=>[a,(5-b)%5],(a,b)=>[a,(b+a)%5]].map(f=>Array.from({length:25},(_,i)=>{const [a,b]=f(Math.floor(i/5),i%5);return 1<<(5*a+b);}));
const seen=new Uint32Array(1<<20);let reps=0;
const known=m=>(seen[m>>>5]>>>(m&31))&1, mark=m=>seen[m>>>5]|=1<<(m&31);
function orbitRepresentative(m){if(known(m))return false;const Q=[m];mark(m);for(let i=0;i<Q.length;i++)for(const g of G){let z=0;for(let t=Q[i];t;t&=t-1)z|=g[31-Math.clz32(t&-t)];if(!known(z)){mark(z);Q.push(z);}}return true;}

for(let r=0;r<=11;r++){
 seen.fill(0);reps=0;
 console.log(census(r));
}
```
