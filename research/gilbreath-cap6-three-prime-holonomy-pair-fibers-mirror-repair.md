# Pairwise prime-wheel multiplicity and the reflected triple obstruction

Continue the complete cap-six span39 primitive compiler on the fixed 527→622 phase, half-gap span625, in the wheel1155. Shannon's carrier-level result gives the three-prime minimal nonface {17,19,23}. We refine it to the full marked fourth-row multiplicity and then isolate the local integral error on each compatible phase triple.

## Marked pairwise optimum (exact)
```
primes   maximum          unique phases
17,19    152882380800     4,9
17,23    380507258880     4,5
19,23    1063004405760    9,4
```
The all-prime optimum is zero because the triple has no carrier. Each pair maximum moves at least one coordinate away from its individually optimal phase. Even allowing nonoptimal phases, the phase compatibility graph has only two triangles: (4,9,18) and (15,8,14). Neither extends to a true carrier. The exact nonzero phase tables are:
```
17,19: (4,9)=152882380800, (15,8)=147975045120
17,23: (4,5)=380507258880, (4,7)=68797071360, (4,11)=17836277760, (4,14)=5733089280, (4,18)=169869312000, (4,21)=39258685440, (15,2)=39016857600, (15,4)=152599265280, (15,11)=12651724800, (15,14)=108716359680, (15,18)=5643509760, (15,21)=12262440960
19,23: (8,5)=676457349120, (8,10)=203843174400, (8,14)=226492416000, (9,4)=1063004405760, (9,18)=203843174400, (9,22)=127401984000, (18,2)=108716359680, (18,7)=144955146240, (18,14)=28991029248, (18,18)=38050725888
```
This is an exact local-span39 compiler, not an upper bound on unrestricted full-apex fibers.

## The missing bit is a local forbidden-site repair
Forget the row label only for the following separate physical-carrier count. Both phase triples have minimum violation count exactly one, charging each selected site once per additional prime violated. The complete set of possible single violations is:
```
4,9,18: 610 (mod 17) : 13992965829349964445910207260996403200000
612 (mod 23) : 20989448744024946668865310891494604800000
613 (mod 19) : 13992965829349964445910207260996403200000
15,8,14: 15 (mod 19) : 4664321943116654815303402420332134400000
16 (mod 23) : 6996482914674982222955103630498201600000
18 (mod 17) : 4664321943116654815303402420332134400000
```
Both counts have exact relative weights 2:3:2 on increasing positions. The first total is 3 times the second:
```
4,9,18: 48975380402724875560685725413487411200000
15,8,14: 16325126800908291853561908471162470400000
```

This is not accidental enumeration. Reflection i↦628−i sends the original physical coordinate 527+2i to 2310−(527+2i), preserving the old wheel; phase r at p goes to −r−1256 mod p. It exchanges these two triples exactly and reverses their forbidden sites. A reflected 0→625 path therefore runs 3→628 in the other chart. In the first chart the two initial intervals 0→7 and 3→7 have 3 and 1 paths, and all paths to the interior after7 pass 7 (next allowed site10 is more than six away from 3); on the far side all allowed paths pass625 before628 (last previous site621 is seven away), so extending at that end costs no multiplicity. The two reflected repairs differ by exactly the initial factor3, not by a loss in their internal shape.

In the first chart the final reachable sites before the blocked window are 603,606,607. Their prefix counts are A,A,2A, since 607 sees both 603 and606 and 606 has only603 as a live predecessor. The three single violation sites 610,612,613 receive respectively 3A,3A,2A; their clean suffix counts are 2,3,3 via 616 and618. Their products are 6A,9A,6A. This produces the exact 2:3:2 Ferrers rectangle. The twin-site reflection is a marked version of the square-sum involution, the two surviving phase triangles are a K3 pairwise-vs-joint overlap reminiscent of the tournament K4 star/XOR register, and the two ends produce a genuine integral gluing factor3 rather than a rational normalization.

## Replay

Use the catalogue build from [the cap-six theorem](https://github.com/eliottcassidy2000/math/blob/e107d03a79da43309c63b76771801250d27031a0/research/gilbreath-wheel1155-complete-cap6-new-primes-hereditary-catalog-filter.md). The hereditary primitive restriction remains exact with two primes: intersect their allowed masks on each *individual* marked path before taking its multiplicity. The single-prime phase tables reduce the pair runs to 6+20+30. 
```js
function pairs(C,singles){const {cap,all,T,P}=C,id=new Map(all.map((x,i)=>[x.s+":"+x.E.join(),i])),order=all.map((_,i)=>i).sort((a,b)=>all[a].s-all[b].s),G=all.map(()=>[]),out=[];
for(let p of [17,19,23])for(let q of [17,19,23])if(p<q){const R=singles.find(x=>x.p===p).phase.filter(x=>x[1]!=="0").map(x=>x[0]),S=singles.find(x=>x.p===q).phase.filter(x=>x[1]!=="0").map(x=>x[0]),A=R.flatMap(r=>S.map(s=>[r,s]));for(let i=0;i<G.length;i++)G[i]=[];
for(let g of P){let counts=new Uint8Array(A.length);for(let a of g.paths){let m=0,n=0;for(let j of a){m|=1<<((p-2*all[j].s%p)%p);n|=1<<((q-2*all[j].s%q)%q)}for(let z=0;z<A.length;z++){let [r,s]=A[z];if(!(m>>r&1)&&!(n>>s&1))counts[z]++}}if(counts.some(x=>x>1))G[g.i].push({j:g.j,counts,g})}
let phase=[],max=0n,rs=[];
for(let z=0;z<A.length;z++){const [r,s]=A[z],good=t=>(r+2*t)%p!==0&&(s+2*t)%q!==0;let val=all.map(()=>0n),prev=all.map(()=>null);
function init(t,E,k){if(k===4){val[id.get(t+":"+E.join())]=1n;return}for(let g=1;g<=cap;g++){let u=t+g,v=527+2*u;if(v%3&&v%5&&v%7&&v%11&&good(u)){let x=g,B=[g];for(let y of E)B.push(x=Math.abs(x-y));init(u,B,k+1)}}}init(0,[],0);
for(let i of order)if(val[i]){for(let a of T[i])for(let j of a)if(good(all[j].s)&&val[i]>val[j]){val[j]=val[i];prev[j]={i};}for(let x of G[i])if(x.counts[z]>1){let n=val[i]*BigInt(x.counts[z]);if(n>val[x.j]){val[x.j]=n;prev[x.j]={i,g:x.g,k:x.counts[z]}}}}
let b=0n,jj=-1;for(let i of order)if(all[i].s===625&&val[i]>b){b=val[i];jj=i}phase.push([r,s,b.toString()]);
if(b>max){max=b;rs=[]}if(b===max&&b){let trace=[];while(prev[jj]){let x=prev[jj];if(x.g)trace.push({a:all[x.i].s,b:all[jj].s,k:x.k,word:x.g.w,paths:x.g.paths.filter(a=>a.every(j=>good(all[j].s))).map(a=>a.map(j=>all[j].s))});jj=x.i}rs.push({r,s,trace:trace.reverse()})}}
out.push({p,q,max:max.toString(),rs,phase});}return out}
```
Here singles is the array of results of the single-prime replay (p,phase), C=build(6,39). The pair phase triangle join gives exactly the two tuples above. For either triangle use this independent forward/backward physical graph replay:
```js
for(let root of [[4,9,18],[15,8,14]]){
 const P=[17,19,23],ok=i=>{let x=527+2*i;return x%3&&x%5&&x%7&&x%11},bad=i=>P.filter((p,j)=>(root[j]+2*i)%p===0);
 let f=Array(626).fill(0n),b=Array(626).fill(0n);f[0]=1n;b[625]=1n;
 for(let i=1;i<=625;i++)if(ok(i)&&!bad(i).length)for(let j=Math.max(0,i-6);j<i;j++)f[i]+=f[j];
 for(let i=624;i>=0;i--)if(ok(i)&&!bad(i).length)for(let j=i+1;j<=Math.min(625,i+6);j++)b[i]+=b[j];
 if(f[625])throw Error("unexpected carrier");
 let z=[];
 for(let i=1;i<625;i++)if(ok(i)&&bad(i).length===1){
  let a=f.slice(Math.max(0,i-6),i).reduce((s,n)=>s+n,0n),c=b.slice(i+1,Math.min(626,i+7)).reduce((s,n)=>s+n,0n);
  if(a*c)z.push([i,bad(i)[0],(a*c).toString()]);
 }
 console.log(root,z);
}
```
