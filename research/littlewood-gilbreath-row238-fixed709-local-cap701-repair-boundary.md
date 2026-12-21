# The fixed cap-709 bank needs at least five retunes to reach 701

Delete 709 from [Euclid's fixed cap-709 bank](https://github.com/eliottcassidy2000/math/blob/2cb2a71a9460863a002bca8ac252ff098e0616de/research/euclid-gilbreath-row238-fixed-integer-fence-cap719.md#improved-fixed-witness-at-cap-709). Exactly two holes become unguarded, **156 and 4410**. All 114 available paid primes through 701 are already present in the remaining bank. No repair changing at most **four** of their residues covers all 490 fixed-intercept holes. This is a local obstruction for the named bank, not a global cap-701 exclusion.

The two earliest holes must be handled by different paid primes: their half-difference is 2127=3·709. Prime 3 is fixed and 709 is gone. But simply allowing two independent switches does not suffice, because each can expose newly unguarded sites. The cover must satisfy all such obligations simultaneously.

## Complete bounded search

A partial sequence retunes each prime at most once. If a hole is currently unguarded, every completing fence must change some as-yet-unused prime to that hole's residue. Enumerate all such legal changes, choosing the current hole with fewest choices. This enumerates every completion within the move budget: ordering independent final prime assignments this way does not affect their final cover. With one move remaining, the new residue must cover every present hole and not lose any unique current coverage of the row being changed.

At budgets 0,1,2,3,4 the recursion enters 1,1,52,2707,139764 nodes, respectively, in each case with no solution. A successful repair also cannot use a new paid prime through 701, since all are already represented. An entirely different cap-701 fence is still possible.

For replay put the pinned arrays in JSON `data.json` with `Q,base,x,F`, taking F from the cap-709 subsection. The verifier below uses exact residues and individual hole coverage counts.
```javascript
const search = (D,cap,maxD)=>{
const F=D.F.filter(([p])=>p<=cap),Q=D.Q;
const U=Array.from({length:2242},(_,j)=>j*2).filter(u=>!Q.includes(u)&&D.base.every(p=>(u+D.x)%p));
const n=F.length,L=U.length,allowed=F.map(([p,r])=>{const bad=new Set(Q.map(q=>q%p)),M=new Map;U.forEach((u,i)=>{const a=u%p;if(!bad.has(a)){if(!M.has(a))M.set(a,[]);M.get(a).push(i)}});return M;});
const boards=F.map(([p,r],j)=>allowed[j].get(r)??[]);
const opts=U.map((u,i)=>F.flatMap(([p,r],j)=>{const z=u%p;return z!==r&&allowed[j].has(z)?[[j,z,allowed[j].get(z)]]:[];}));
const S=new Int32Array(L);boards.forEach(a=>a.forEach(i=>S[i]++));
const original=Array.from(S,(s,j)=>s?null:U[j]).filter(z=>z!==null),selected=new Uint8Array(n),log=[],nodes=[];
const stamp=new Int32Array(L);let serial=0;
function dfs(k){
 nodes[nodes.length-1]++;
 let u=-1,least=n+1,holes=[];
 for(let i=0;i<L;i++)if(S[i]===0)holes.push(i);
 if(!holes.length)return true;
 if(!k)return false;
 for(const i of holes){
  let live=0;
  for(const [j,r,T] of opts[i])if(!selected[j]){
    if(k===1){if(holes.some(h=>!T.includes(h)))continue;
      serial++;for(const z of T)stamp[z]=serial;
      if(boards[j].some(z=>S[z]===1&&stamp[z]!==serial))continue;}
    live++;
  }
  if(!live)return false;
  if(live<least)least=live,u=i;
 }
 for(const [j,r,T] of opts[u])if(!selected[j]){
  if(k===1){if(holes.some(h=>!T.includes(h)))continue;
    serial++;for(const z of T)stamp[z]=serial;
    if(boards[j].some(z=>S[z]===1&&stamp[z]!==serial))continue;}
  selected[j]=1;log.push([F[j][0],F[j][1],r]);
  for(const z of boards[j])S[z]--;for(const z of T)S[z]++;
  if(dfs(k-1))return true;
  for(const z of T)S[z]--;for(const z of boards[j])S[z]++;
  log.pop();selected[j]=0;
 }
 return false;
}
for(let k=0;k<=maxD;k++){nodes.push(0);if(dfs(k))return {cap,original,nodes,log};}
return {cap,original,nodes,log:null};};
const out = search(require("./data.json"),701,4);
console.log(out);
if (JSON.stringify(out)!==JSON.stringify({
  cap:701, original:[156,4410], nodes:[1,1,52,2707,139764], log:null
})) throw Error("census differs");
```
