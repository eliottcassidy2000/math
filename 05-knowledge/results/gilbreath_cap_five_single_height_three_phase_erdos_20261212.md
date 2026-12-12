# Cap-five Gilbreath: one height-three spike and the exact odd-phase cutoff

**PROVED / FINITE-EXACT.** In an increasing odd wheel-unit block with all half-gaps in [1,5], the difference row at depth 30 has at most one 3. For an apex at depth at least 31 to fail on the **odd phase** of that row, its entire depth-30 input segment must contain that single 3 and otherwise only 1s. There are exactly 20 admissible such words, in ten reversal pairs, and they have length at most 40 gaps. Thus depth 40 excludes this phase unconditionally for actual primes greater than 19. **CONDITIONAL:** The cutoff in this phase is sharp for actual consecutive primes under Dickson's conjecture. This does not improve the overall cap-five depth-46 upper bound, which still needs the even phase; it does isolate the two mechanisms.

The starting pentagon gate is Euler's reduction, as described in [Gauss's cap-five certificate](https://github.com/eliottcassidy2000/math/commit/1b7e4e6d3af2ac6edd2a3c7128ba5c2df0eb4d44). The [synchronized-wheel upper/lower certificates](https://github.com/eliottcassidy2000/math/commit/0c5304a77358b66202e4dc1e833b8662fd7fd287) give the existing overall depth 46 cutoff and a depth-45 admissible word. Here we classify only the phase containing an odd height-three spike, and explicitly disallow a second such spike anywhere in the same capped block.

## The unique spike

Write a half-gap as d and let the odd wheel be W=3·5·7·11·13·17·19. Use coordinates x modulo W with p=2x+W, so the unit test is gcd(x,W)=1. Steps have length d≤5. A gap between adjacent wheel units longer than 5 cannot be crossed; hence each possible capped word is confined to one of the finite ordered wheel components.

At depth one the cap is 4. To attain 4 at depth two a 4 from adjacent raw gaps 1,5 would have to border a 0 from a repeated 1 or 5; two equal steps 1 or 5 visit all classes modulo 3, which is impossible. Therefore depth two has cap 3. If a deeper apex equals 3, maximum parentage requires every depth-two entry in its ancestor interval to be 0 or 3. Adjacent depth-one entries are equal mod 3, so they lie in {0,3}, {1,4}, or {2}. The constant case {2} is impossible. In the {0,3} case, the raw gaps themselves lie in one class mod 3. A nonzero class cannot take two steps by the same mod-3 argument; class zero makes every gap 3. Thus only the {1,4} case survives: successive raw gap labels differ by 1 or 4, exactly a walk on the pentagon with vertices 1,...,5.

The full wheel search for pentagon paths finds exactly four placements at length 31, in four different components, and none at length 32. Of the four length-31 words only the two reversals
```
2154545451515451515432123454543
3454543212345151545151545454512
```
have apex 3. Each belongs to a different component; there is only one placement in either component. Therefore a whole cap-five block contains at most one 3 in its depth-30 row, and the next row has cap 2 everywhere.

## Phase separation and the 40-gap witness

A later apex of 2 forces every depth-31 ancestor entry into {0,2}, again by maximum parentage. Then all entries of the depth-30 ancestor segment have the same parity. This bit can be read directly from the uncontracted gaps: D^30 mod 2 has exactly the taps 0,2,...,30. It is **not** the parity of the first 32 gaps, which instead gives D^31 mod 2.

If the phase is even, only 0s and 2s occur in that depth-30 segment. If it is odd, there must be a 3: an all-one segment gives apex 0. By uniqueness there is exactly one 3 and all other entries must be 1. At the next row the single spike gives a lone 2 if at an endpoint, or two adjacent 2s if in the interior. Any possible odd-phase extension can therefore be enumerated by growing each end of the specified 31-gap anchor only when the new depth-30 reading equals 1. The two end searches are independent because each new 31-gap window extending an anchor endpoint sees only extensions on that side. The exact integer apex is still checked at every completed word, rather than declaring every possible pulse to survive.

For the first anchor the right extension list contains only the empty word, and the left list contains eleven choices (including empty), with maximal extension length nine. Reflection swaps these statements for the second anchor. The ten nonempty choices per orientation all have apex 2 and all pass full offset admissibility. The counts per orientation by gap length 32–40 are 1,1,1,1,1,2,1,1,1. In particular
```
4323454542154545451515451515432123454543
```
has 40 gaps and depth-39 apex 2. Its depth-30 input is nine 1s followed by a 3. This gives the sharp wheel-level odd-phase obstruction; the long even-phase obstruction does not reduce to this spike.

## What consecutivity changes

For a fixed gap word, let S consist of 0 and its ordinary partial sums (twice the half-gap partial sums). Full residue admissibility means that S does not cover all classes modulo any prime. It is necessary for arbitrary late occurrences, and the finite test requires checking only primes at most |S|. To see its status when one insists on actual consecutive primes, assign a distinct auxiliary prime larger than the ordinary span to each integer offset h inside the span but outside S. Use CRT to pick a translation n≡−h modulo that auxiliary prime. At primes dividing the resulting modulus W', no target form W'x+n+s, s∈S vanishes, since 0<|s−h| is smaller than that prime. At primes not dividing W', the marked forms remain admissible since W' is invertible there. Dickson's conjecture for these forms would thus make all marked values prime infinitely often while all intermediate omitted offsets are composite. This is a conditional lift, not an observation of the word. It is the same CRT device used in [Banks–Freiberg–Turnage-Butterbaugh, *Consecutive primes in tuples*](https://www.impan.pl/shop/publication/transaction/download/product/83188); their unconditional theorem selects a subset from a sufficiently large tuple, not every marked site of this specific tuple.

## Three archive draws

- [March modular tournament enumeration](https://github.com/eliottcassidy2000/math/commit/aca54c0de4b88a00effa84cbffbdbd93a135e814): compute in ordered modular charts before closing the global condition. Here we keep actual realization coordinates to distinguish one occurrence from a word list; we then check primes not in the base wheel on the exact offset set.
- [July alignment-band confinement](https://github.com/eliottcassidy2000/math/commit/05b1b1785b6289e26588c9b5b4656419e1a3e83c): use exact window cutoffs to keep a local certificate local. Here position 1 versus 3 in the height-three row and the cap-five component walls determine the true extension lists.
- [October pentagon flow cone replay](https://github.com/eliottcassidy2000/math/commit/070879ed5b6e8154015a4fa96aff2ea8936e672d): certify disjoint cases rather than infer coverage from orbit totals. Here the wheel is cut into disjoint components before searching, and the pentagon is traversed with exact integer gap labels, not an unmarked adjacency statistic.

## Exact replay

Search 638,474 partial pentagon paths at length 31 and 563,386 at length 32; verify each of the 20 nontrivial odd-phase extensions and its full offset admissibility. The wheel contains 153,560 ordered components. The integer update, rather than the modulus, determines the final apex.

```js
function wheel(W,ps,H){
 const ok=new Uint8Array(W).fill(1);
 for(const p of ps)for(let x=0;x<W;x+=p)ok[x]=0;
 let cut=-1;for(let x=1;x<W;x++)if(ok[x]&&Array.from({length:H},(_,i)=>ok[(x+i+1)%W]).every(x=>!x)){cut=x;break;}
 if(cut<0)throw Error("cut");
 let out=[],c=[],prior=-Infinity;for(let j=1;j<=W;j++)if(ok[(cut+j)%W]){
  if(j-prior>H){if(c.length)out.push(c);c=[];}c.push(j);prior=j;
 }
 if(c.length)out.push(c);return out;
}
function pentSearch(rows,L){
 let nodes=0,count=0;const w=new Uint8Array(L),words=new Set(),loc=[];const dif=[[],[2,5],[1,3],[2,4],[3,5],[1,4]];
 for(const r of rows){if(r.length<=L)continue;const n=r.length;let start=0;const ix=new Map(r.map((x,i)=>[x,i]));
  function dfs(i,s,v){nodes++;if(s===L){const word=Array.from(w).join("");words.add(word);loc.push([r[0],r.at(-1),r[start],r[i],word,ap(word)]);count++;return;}
    for(const d of v?dif[v]:[1,2,3,4,5]){const j=ix.get(r[i]+d);if(j!==undefined&&j<=n-L+s){w[s]=d;dfs(j,s+1,d);}}
  }
  for(let i=0;i<n-L;i++){start=i;dfs(i,0,0);}
 }
 return {nodes,count,words:[...words].sort(),loc};
}
function ap(word){let w=Array.from(word,Number);while(w.length>1)w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));return w[0];}
function admiss(word){
 let t=[0],p=[];for(const x of word)t.push(t.at(-1)+Number(x));
 for(let i=2;i<=t.length;i++)if(!p.some(j=>i%j===0))p.push(i);
 return p.filter(pr=>new Set(t.map(x=>(2*x)%pr)).size===pr);
}
function spikeExtensions(rows,loc){
 const gives=[];
 for(const [left,right,start,end,word,m] of loc)if(m===3){
  const c=rows.find(x=>x[0]===left&&x.at(-1)===right),si=c.indexOf(start),ei=c.indexOf(end);
  const w=[...word].map(Number);
  function sides(i,dir,u){
    let out=[[]];
    for(let j=i+dir;j>=0&&j<c.length&&Math.abs(c[j]-c[i])<=5;j+=dir){
      const d=Math.abs(c[j]-c[i]), z=dir<0?[d,...u.slice(0,30)]:[...u.slice(-30),d];
      if(ap(z)===1)for(const a of sides(j,dir,z))out.push(dir<0?[...a,d]:[d,...a]);
    }
    return out;
  }
  const L=sides(si,-1,w),R=sides(ei,1,w);let best=[],max=-1,non=0,ad=0;const hist={};
  for(const l of L)for(const r of R)if(l.length+r.length>0){
    const u=l.join("")+word+r.join(""),a=ap(u);
    if(a===2){non++;if(admiss(u).length===0){ad++;hist[u.length]=(hist[u.length]??0)+1;if(u.length>max){max=u.length;best=[u,l.length,r.length];}}}
  }
  gives.push({word,L:L.length,R:R.length,maxSides:[Math.max(...L.map(x=>x.length)),Math.max(...R.map(x=>x.length))],non,ad,max,best,hist});
 }
 return gives;
}
const ps=[3,5,7,11,13,17,19],W=ps.reduce((a,b)=>a*b,1);
const rows=wheel(W,ps,5),p31=pentSearch(rows,31),p32=pentSearch(rows,32);
if(rows.length!==153560||p31.nodes!==638474||p31.count!==4||p32.count!==0)throw Error("wheel");
const peaks=p31.loc.filter(a=>a.at(-1)===3);
if(peaks.length!==2||new Set(peaks.map(a=>a[0])).size!==2)throw Error("isolation");
const d=spikeExtensions(rows,p31.loc);
for(const a of d){
 if(a.ad!==10||a.non!==10||a.max!==40||a.best[0].length!==40||ap(a.best[0])!==2||admiss(a.best[0]).length)throw Error(a);
 const v=[...a.best[0]].map(Number);
 const row30=Array.from({length:10},(_,i)=>ap(v.slice(i,i+31)));
 if(row30.filter(x=>x===3).length!==1||row30.some(x=>x!==1&&x!==3))throw Error("phase");
}
console.log({n31:p31.nodes,n32:p32.nodes,peaks,d});

```
