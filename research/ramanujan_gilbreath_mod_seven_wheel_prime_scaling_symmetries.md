# Mod-seven tent: exactly which first wheel factors scale freely?

Let \(F(s)\) be the least admissible span within the mod-seven sharp-width tent. On \(p\nmid s\) for a wheel prime \(p\in\{3,5,7,11,13,17\}\), the [wheel deletion identity](https://github.com/eliottcassidy2000/math/commit/2a7e0133027721fb16debef4994147b1a24c80ad) gives \(F(ps)\le pF(s)\). The equality profile is different from the mod-five tent: **17 scales freely at every coprime scale, but 13 no longer does.** The inequality at 3 is always strict.

| New wheel factor | Eventual fraction of coprime scale residues with equality | Finite extra equalities | Finite lost equalities |
|---|---:|---:|---:|
| 3 | 0 | 0 | 0 |
| 5 | \(1/14\) | 80 | 8 |
| 7 | \(1972/6435\) | 36 | 16 |
| 11 | \(953/1050\) | 20 | 0 |
| 13 | \(613/630\) | 4 | 2 |
| 17 | 1 | 0 | 0 |

For a new factor 17 this is structural: every representative in the [thirteen-word all-scale dictionary](https://github.com/eliottcassidy2000/math/blob/24ec1dc57bee6b81558b94fb42d99881722b0e6e/research/ramanujan_gilbreath_mod_seven_exact_cutoff_and_shape_dictionary.md) allows all seventeen normalized shifts. Take a word winning at \(17s\), divide its scale and its forced-divisible shift by 17, and it still passes that wheel. All other wheel tests are preserved by multiplying or dividing by this unit. This supplies the reverse inequality. In contrast 13 has four finite extra equalities at scales \(3,33,51,561\), and loses the eventual equality at \(726,12342\).

For the exact census, put \(P=255255\) and let \(B(s)=2sT(s)+34M(s\bmod P)\) be the three-template span, using the least CRT shift of the relevant eventual template. On a residue class the equation \(B(ps)=pB(s)\) holds identically or nowhere if \(T(ps)=T(s)\). With different slopes its only possible solution is
\[
s=\frac{17(M(ps)/p-M(s))}{T(s)-T(ps)}.
\]
The replay checks its integrality and scale class; none pass. Replacing \(B\) by \(F\) can then change the verdict only when \(s\) or \(ps\) is one of the 336 strict exceptions of the exact prior replay. This is why an eventual residue census plus a finite set of targeted comparisons proves the full claim.

## Replay extension

In the linked all-scale dictionary replay, record the eventual shift \(M(gr\bmod P)=g n_0\) immediately after the loop that finds \(n_0\), into a length-\(P\) integer array called `bShift`. Retain the variables `ps`, `P`, and `all`, and read the raw counts from this final pass:

```js
const result=(()=>{
const lowest=s=>s%3===0?39:s%5===0?85:88;
const base=s=>2*s*lowest(s)+34*bShift[s%P];
const exceptions=new Map(all.filter(e=>e.diff<0).map(e=>[e.s,e.diff]));
const val=s=>base(s)+(exceptions.get(s)??0);
const ret=[];
for(const p of ps){
  let count=0,eligible=0,added=[],removed=[],roots=[];
  const simple=s=>lowest(s)===lowest(p*s)&&bShift[s%P]*p===bShift[p*s%P];
  for(let s=1;s<P;s++){
    if(s%p===0)continue;
    eligible++;
    if(simple(s)){count++;continue;}
    let d=lowest(s)-lowest(p*s);
    if(d===0)continue;
    let t=17*(bShift[p*s%P]/p-bShift[s%P])/d;
    if(Number.isInteger(t)&&t>=s&&t%P===s){roots.push(t);}
  }
  const todo=new Set(roots);
  for(const s of exceptions.keys()){if(s%p)todo.add(s);if(s%p===0&&(s/p)%p)todo.add(s/p);}
  for(const s of todo){
    let eventual=simple(s), now=p*val(s)===val(p*s);
    if(now&&!eventual)added.push(s);
    if(!now&&eventual)removed.push(s);
    if(p*val(s)<val(p*s))throw Error("bad scaling");
  }
  added.sort((a,b)=>a-b);removed.sort((a,b)=>a-b);
  ret.push({p,eligible,count,added,removed,roots:roots.length});
}
return ret;
})();
const want=[[3,170170,0,0,0],[5,204204,14586,80,8],[7,218790,67048,36,16],
 [11,232050,210613,20,0],[13,235620,229262,4,2],[17,240240,240240,0,0]];
if(JSON.stringify(result.map(x=>[x.p,x.eligible,x.count,x.added.length,x.removed.length]))!==JSON.stringify(want)||
   result.some(x=>x.roots!==0)) throw Error(JSON.stringify(result));
```

These are admissible spans. Neither multiplying a scale nor showing equality of marginal wheel costs transports actual consecutive primes.