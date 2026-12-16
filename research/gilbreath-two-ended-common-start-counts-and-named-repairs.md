# Counting common starts and pricing a named start in the two-ended wheel

The [common-start tax](https://github.com/eliottcassidy2000/math/blob/bd048177571a47b3af95b15834fda50c4e2248c9/research/gilbreath-two-ended-phases-common-start-tax.md) locates the joint-only failures of the two cap-18 phases. It asks whether the starting residue can be chosen. Here the full distribution of permissible starts is counted, and then the repair cost is computed when that residue is **already named**.

Fix an odd prime \(p>1033\), and take a nonzero half-gap shift \(a\bmod p\). In the phase descriptions, both flat blocks begin at index 6 with constant term 35. For an original start \(x\bmod p\), write \(t\) by \(x\equiv-2(35+at)\). This is a bijection between actual start residues and normalized addresses.

## The joint histogram at the nominal maxima

The entries count nonzero shifts \(a\bmod p\), classified by the number of usable common start residues \(x\bmod p\), not by number of prime occurrences. Use the nominal pairs of deficits \((p-L_0,p-L_4)=(6,2),(8,4),(2,6),(4,8)\), in order by \(p\bmod8\).

| \(p\bmod 8\) | zero starts | one | two | three | four | Total joint \((a,x)\) pairs |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 5 | 19 | \(p-25\) | 0 | 0 | \(2p-31\) |
| 3 | 0 | 0 | 17 | 23 | \(p-41\) | \(4p-61\) |
| 5 | 5 | 19 | \(p-25\) | 0 | 0 | \(2p-31\) |
| 7 | 0 | 1 | 16 | 24 | \(p-42\) | \(4p-63\) |

In the positive exceptional shift \(a=52\) in the \(p\equiv5\) row, the two optimal eight-mark repairs do **not** give the same starts. Shortening phase 0 rescues normalized addresses \(\{1,2,3\}\); shortening phase 4 rescues \(\{4,5\}\). Their intersection is empty. This difference vanishes if the observer records only that two repairs exist.

To compute the table, put \(d=\min(p-L_0,p-L_4)\). The longer flat block leaves the holes \(6-d,\ldots,5\). Each end mark of index \(j\) and offset \(b\) forbids hole \(t\) precisely when \(a=(35-b)/(j-t)\), using indices modulo \(p\). Distinct rational comparisons in the replay have determinant magnitude at most 916; their reductions are distinct at the stated primes. Thus one finite table lists every exceptional shift. The remaining shifts miss none of the displayed holes due to the ends.

## The separate right-strip bill at a named \(x\)

First check the fixed heads. If either head hits \(t\), no amount of shortening can fix it for this prime. Otherwise set \(u=[t-6]_p\). Any permissible length at this prime satisfies \(L\le u\), because \(u\) is the first index within the flat run that would hit the named start. Let \(L_i^*\) be the largest length at most \(u\) in the correct phase class, \(3\bmod 8\) for phase 0 and \(7\bmod 8\) for phase 4. Set \(\delta=u-L_0^*\) and assume \(u\ge24\), so that dropping sixteen flat marks still leaves eligible lengths in both phases.

Measured **after** this flat-block restriction, the two right strips together cost at most **16 additional flat marks**, at this named prime and start. Equality occurs in exactly the following residue cases (assuming the heads passed):

| \(\delta\) | \(a\bmod p\) | Loss in phase 0 | Loss in phase 4 |
|---:|---:|---:|---:|
| 0 | 4 | 0 | 16 |
| 4 | 4 | 16 | 0 |
| 6 | 6 | 16 | 0 |
| 6 | 30 | 8 | 8 |

Indeed, let \(\delta_i=u-L_i^*\), so \(\delta_4=[\delta+4]_8\). Dropping \(8n\) in phase \(i\) puts suffix index \(6+L_i^*-8n+k\) at normalized displacement \(k-\delta_i-8n\) from \(t\). The forbidden values are exactly \((35-R_{i,k})/(k-\delta_i-8n)\), omitting zero denominators. The first three steps \(n=0,1,2\) suffice: the replay checks the first unblocked step in each phase and checks that the sum of those steps is at most two. It also checks that the maximum prime factor of a nonzero cross determinant is 617, so modular coincidences do not add exceptions for \(p>1033\). For each row there are enough \(u\) with the named congruence to avoid all seven distinct combined head constraints. At smaller \(u\), there may be too few eligible lengths; one clips the options before taking the first unblocked step.

The result is local at the named prime, not a guarantee for arbitrary residues at all other primes. It does not assert both phases can be consecutive prime sequences from one start: their first gaps differ. Separately, the [eight-gap Lucas witness at shift 12](https://github.com/eliottcassidy2000/math/blob/8f704d1b9ea7775343d830e9b7a80762b9d1dcc4/research/gilbreath-shift-twelve-first-certified-eight-gap-packet.md) does certify one literal packet.

Three atlas lenses: [CRT bucket exclusivity](https://github.com/eliottcassidy2000/abstract-structures/blob/460cc4514b8d8a6e6436a6096c92ce9a8d20eb04/concepts/guarded-computation/crt-bucket-fractional-versus-single-start.md), [marked endpoints](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/square-sum-endpoints), and [capacity versus coherence](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/coherence-vs-cost). The new invariant is the set of surviving start addresses, not just the cost or the number of abstract repairs.

```js
const H=[[0,0,2,9,17,17],[0,2,2,9,17,17]],R=[[51,65,75,87,95],[51,65,75,87,87]],D={1:[6,2],3:[8,4],5:[2,6],7:[4,8]};
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function key(n,d){const g=gcd(n,d)*Math.sign(d);return [n/g,d/g].join("/");}
function build(ds){
 const d=Math.min(...ds),holes=Array.from({length:d},(_,i)=>6-d+i),tab=new Map();
 const E=H.flatMap((h,i)=>[...h.map((b,j)=>[j,b]),...R[i].map((b,j)=>[6-ds[i]+j,b])]);
 for(const t of holes)for(const [j,b] of E)if(j!==t){
  const a=key(35-b,j-t);if(!tab.has(a))tab.set(a,new Set());tab.get(a).add(t);
 }
 return {holes,tab};
}
function scan(c){
 const ds=D[c],bank=[ds,ds.map((d,i)=>d+(i===0?8:0)),ds.map((d,i)=>d+(i===1?8:0))].map(build);
 const keys=[...new Set(bank.flatMap(b=>[...b.tab.keys()]))];const count={},fix=[];
 for(const a of keys){
  const S=bank.map(({holes,tab})=>holes.filter(t=>!tab.get(a)?.has(t)));
  const k=S[0].length;count[k]=(count[k]??0)+1;
  if(!k)fix.push([a,...S.slice(1),[...new Set([...S[1],...S[2]])].sort((x,y)=>x-y)]);
 }
 count[bank[0].holes.length]=(count[bank[0].holes.length]??0)-keys.length;
 const weighted=Object.entries(count).reduce((s,[k,v])=>s+Number(k)*v,0);
 const K=keys.map(s=>s.split('/').map(Number));let lim=0;
 for(const [n,d] of K)for(const [m,e] of K)lim=Math.max(lim,Math.abs(n*e-m*d));
 return {c,ds,count,fix,weighted,lim};
}
function right(phase,delta){
 const L=Array.from({length:6},(_,n)=>new Set(R[phase].map((b,k)=>[35-b,k-delta-8*n]).filter(([,d])=>d).map(([a,d])=>key(a,d))));
 const n0=[...L[0]],out={};
 for(const a of n0){let k=0;while(L[k]?.has(a))k++;out[a]=k;}
 return out;
}
function top(n){n=Math.abs(n);let z=1;for(let p=2;p*p<=n;p++)if(n%p===0){z=p;while(n%p===0)n/=p;}return Math.max(z,n);}
const rightValues=[];for(const T of R)for(let delta=0;delta<8;delta++)
 for(let n=0;n<=2;n++)for(let k=0;k<5;k++){const d=k-delta-8*n;if(d)rightValues.push([35-T[k],d]);}
let largest=0;
for(const [a,b] of rightValues)for(const [u,v] of rightValues)
 largest=Math.max(largest,top(a*v-u*b));
if(largest!==617)throw Error("right comparison primes");
const rows=[];
for(let d=0;d<8;d++){
 const e=right(0,d),f=right(1,(d+4)%8), K=[...new Set([...Object.keys(e),...Object.keys(f)])];
 if(K.some(a=>(e[a]??0)+(f[a]??0)>2))throw Error("16 not sharp");
 for(const a of K)if((e[a]??0)+(f[a]??0)===2)rows.push([d,a,e[a]??0,f[a]??0]);
}
if(JSON.stringify(rows)!=='[[0,"4/1",0,2],[4,"4/1",2,0],[6,"6/1",2,0],[6,"30/1",1,1]]')
 throw Error("named repair list");
const table=[];
for(const c of [1,3,5,7]){
 const v=scan(c);if(v.lim>1033)throw Error("union comparison");
 table.push([c,v.count,v.weighted]);
 if(c===5 && JSON.stringify(v.fix.find(r=>r[0]==="52/1")?.slice(1))!== '[[1,2,3],[4,5],[1,2,3,4,5]]')
 throw Error("named split");
}
if(JSON.stringify(table)!=='[[1,{"0":5,"1":19,"2":-24},-29],[3,{"2":17,"3":23,"4":-40},-57],[5,{"0":5,"1":19,"2":-24},-29],[7,{"1":1,"2":16,"3":24,"4":-41},-59]]')
 throw Error("common starts");
```
