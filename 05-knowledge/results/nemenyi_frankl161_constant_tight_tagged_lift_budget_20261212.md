# Frankl 161: retain witness tags in the constant-coordinate lift

In the split two-witness seven-edge branch, suppose exactly one of the other two tight coordinates is constant on the seven edge bases. For the remaining five-active-column graph \(K_3+K_2\) at original ground size 15, an 80-row lift can leave **at most two uncharged rows**. It cannot have a single inactive trace among the varying coordinate's basis members, more than two among the constant coordinate's basis members, or more than three among the varying coordinate's basis members. This is a restriction of one surviving chart, not an exclusion of all cases at 161.

Use the same \(x,y,z,u,v,H,L,\mathcal G\) conventions and stabilized assumptions as [the both-vary lift budget](https://github.com/eliottcassidy2000/math/commit/298b52b472247247cb3f32ed788a30d35e130daa). Let \(y\) be constant and \(z\) vary. The constant is 1 by the earlier single-mark lower bound. We use the [split absorber constraints](https://github.com/eliottcassidy2000/math/commit/4dac2f52e0aab0c4db0e1425f2734ea79a519f42). Write \(T\) for the five active exterior points, \(I\) for the other exterior points after removing \(x,y,z,u,v\), and \(l\) for the number of nonempty unions of witness graph edges. The two surviving graphs have \(l=7,9\), respectively, and their untagged empty-intersection join minimum \(m\) from the both-vary paper is 5 in both cases.

## 1. A projection cannot forge a generator below a constant-mark exception

Every original \(x\)-free set missing \(y\) belongs to \(L\setminus H\), since all seven complete edge bases have \(y\). In particular no projected \(x\)-bearing row can be contained in such a set, by upward closure of \(H\) in \(\mathcal G\). Thus if this set was an original join-irreducible (basis row), it is still join-irreducible after projecting away \(x\): all projected proper subrows are actually available without \(x\).

In particular every \(z\)-basis is a projected basis (it avoids both \(x\) and \(y\)), so it contains **at most one of the two degree-77 witnesses**. Indeed, removing a projected basis containing both witnesses would leave 153 rows at cap 76, contrary to the pinned smaller-cap input. Every \(y\)-basis avoids *both* witnesses: adjoin the basis to a \(z\)-omitting complete \(x\)-edge; by separation it still omits \(z\), whereas all witness-bearing edge bases have \(z\). This uses variation of \(z\), not variation of \(y\).

## 2. A finite tagged join count

As in the both-vary proof, for each nonempty edge union \(S\subseteq T\) the \(00\) trace in \(H\) contains all three rows with exterior \(S\) and witness tag \(u,v,uv\). Joining \(y\)-bases, \(z\)-bases, or independently selected pairs from both families gives the respective traces \(10,01,11\). In each trace, the collection of adjoined exteriors has empty intersection, by maximality and independence. In the latter two traces no adjoined row contains both witnesses; in the first trace none contains either.

Projection onto \(T\cup\{u,v\}\) is only a relaxation; its following exact minima apply to both graphs:
* The unweighted union of the three tagged packets after adjunction has at least **11** masks.
* With a full-inactive group and one additional bank, charge zero on full-inactive masks that could be shell rows. If the other bank pays for every mask, the minimum is **7**. If the other bank is also allowed to erase its full-active \(uv\) mask, the minimum is **6**.

To see the shell masks in the second calculation, a full-inactive trace in layer \(11\) erases the three full-active tags (the top and the two witness co-singletons) and the \(uv\) mask at each co-singleton of an active point. Any nonfull-inactive trace can lose only its full-active \(uv\) mask. Merging all the nonfull traces into one bank and erasing that mask gives a safe lower bound: projected masks surviving in that bank each have at least one physical non-shell occurrence. If there are exactly two inactive traces, one full, the other must be empty by the empty intersection. Since \(|I|\ge2\), the empty trace loses no row to the shell. If no inactive trace is full, let \(g\) be their number. For \(g=1\) the single trace is empty and gives at least 11 rows. For \(g\ge2\) each group has the full-active \(uv\) mask, buying at least \(g-1\) additional occurrences beyond the 11 projected masks; at most \(g\) can be shell. Such a double layer contributes at least 10.

## 3. The remaining lift budget

Charge \(n+4+3l\) rows before the \(10,01,11\) additions: the original \(x\)-bearing shell, four witness-free \(x\)-edge lifts, and the \(3l\) witness-bearing packet rows in \(00\). These charges are disjoint. Denote the numbers of inactive traces among \(y\)-bases and \(z\)-bases by \(g_y,g_z\). For the \(10\) layer, every exterior mask comes with three witness tags. Its untagged minimum is five, and each extra inactive trace adds at least one more occurrence of the full active mask. Only the co-singleton missing \(z\) can be lost to the shell. If \(g_y=1\) the trace is empty and loses none. Therefore \(10\) contributes at least 15, or at least \(15+3(g_y-1)-1\) when \(g_y\ge2\).

For the \(01\) layer, the minimum is 11 tagged masks, and every inactive group contains at least two full-active tags, since its bases have at most one witness. Among these masks there are only three possible projected tags; only the co-singleton missing \(y\) can be lost to the shell. This gives at least 11 new rows if \(g_z=1\) (empty inactive trace), or at least \(11+2g_z-4\) if \(g_z\ge2\). The \(11\) layer contributes at least six by the tagged shell screen.

For \(K_3+K_2\) and \(n=15\) the baseline is 46, so \(80\ge46+15+11+6=78\), with only two spare rows. In particular \(g_y\le2\), \(g_z\le3\), and the double layer needs some full inactive trace (otherwise it contributes at least ten). If \(g_z=1\), that trace is empty and the double layer uses exactly the inactive traces of the \(y\)-bases. Then \(g_y=1\) leaves no full trace; \(g_y=2\) forces a contribution of at least seven in \(11\) and at least 17 in \(10\), making \(46+17+11+7=81\). Thus \(g_z\ge2\). If \(g_y=1,g_z=2\), the double layer has exactly two groups so at most one row can remain uncharged; if \(g_y\ge2\) or \(g_z=3\), there is no uncharged row under these bounds.

These are physical row counts in \(H\), not the feasibility of a relaxed model. They do not address the case where both other tight coordinates are constant, or close this one-varying case. The new restrictions make the residual check an equality/near-equality problem for **compatible** \(y\)- and \(z\)-basis traces, rather than independent marginal masks.

## Exact finite replay

The routines keep an omission union and the exact set of generated row masks (one or two banks). Every completion must choose a mask omitting the first not-yet-omitted point. The extra-bank step also allows a zero-new-omission choice until that bank is nonempty. This does not miss a minimum: both generated row sets only grow, and an additional candidate that changes neither the omission union nor a bank's required occupancy can be discarded. The common witness tag uses bits 32 and 64. All intersections and shell charges are integer bitset operations.

```js
function best(edges){
 const T=31,W=96,U=127,L=new Set([0]);for(const e of edges)for(const s of [...L])L.add(s|e);L.delete(0);
 const f=[],pc=x=>{let c=0;for(;x;x&=x-1n)c++;return c},bit=x=>1n<<BigInt(x);
 for(let b=0;b<=U;b++)if((b&W)!==W)f.push([b,U^b,[...L].reduce((a,s)=>a|bit(s|b|32)|bit(s|b|64)|bit(s|b|96),0n)]);
 let B=3*L.size+1, sol, cnt=0;const M=Array.from({length:128},()=>new Set);
 function go(m,v,path){
  if(pc(v)>=B||M[m].has(v))return;M[m].add(v);cnt++;
  if(m===U){B=pc(v);sol=path;return;}
  const k=(U^m)&-(U^m);
  for(const [b,o,c] of f)if(o&k)go(m|o,v|c,[...path,b]);
 }
 go(0,0n,[]);return {l:L.size,B,sol,cnt};
}
function weighted(edges,loss){
 const T=31,W=96,U=127,L=new Set([0]);for(const e of edges)for(const s of [...L])L.add(s|e);L.delete(0);
 const f=[],pc=x=>{let c=0;for(;x;x&=x-1n)c++;return c},bit=x=>1n<<BigInt(x);
 for(let b=0;b<=U;b++)if((b&W)!==W)f.push([b,U^b,[...L].reduce((a,s)=>a|bit(s|b|32)|bit(s|b|64)|bit(s|b|96),0n)]);
 let B=3*L.size+1, sol, cnt=0;const M=Array.from({length:256},()=>new Set);
 const shell=[31|32,31|64,127,...[1,2,4,8,16].map(e=>127^e)].reduce((s,x)=>s|bit(x),0n);
 function go(m,v,w,path){
  let p=pc(v)+pc(w);
  if(p>=B)return;
  const key=v|(w<<128n), h=m|(w?128:0);
  if(M[h].has(key))return;M[h].add(key);cnt++;
  if(m===U&&w){B=p;sol=path;return;}
  const k=(U^m)&-(U^m);
  for(const [b,o,c] of f){
    if(o&k)go(m|o,v|(c&~shell),w,[...path,[0,b]]);
    if(o&k||!w)go(m|o,v,w|(c&~(loss?bit(127):0n)),[...path,[1,b]]);
  }
 }
 go(0,0n,0n,[]);return {l:L.size,B,sol,cnt};
}
for(const E of [[3,5,24],[3,5,6,24]]){
 const got=[best(E).B,weighted(E,0).B,weighted(E,1).B];
 if(got.join()!=="11,7,6")throw Error(got);
 console.log(got);
}
```
