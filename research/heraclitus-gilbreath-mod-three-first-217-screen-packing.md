# Fourteen disjoint obstructions to sparse mod-three screening

2026-12-19. The [zero-exact-read proof](https://github.com/eliottcassidy2000/math/blob/d55c491c823f05ed25d8211ba57b276400384519/research/heraclitus-gilbreath-zero-exact-reads-mod-three-phase.md) uses 29 mod-three screens on its first-217-source prefix. For that **prefix verifier**, at least 14 such screens are necessary. This is a lower bound on the number of specified cut conditions to discharge all early bad-wall candidates by cut 217, not on exact source reads, not a lower bound for proofs that also use later consistency, and not a theorem about arbitrary prime gaps.

A witness is a positive cap-36 half-gap word with the supplied mod-8 colors through depth 64, an early wall value above 1, and a violation set S of cuts where its cumulative mark starting at 3 is divisible by 3. Any sufficient screen bank must intersect S. The following violations come from 14 distinct witnesses and are pairwise disjoint:

```
217
147, 148
44, 54
179, 184, 185
213, 214, 216
69, 73, 75, 76
150, 151, 153, 158
149, 152, 154, 157
31, 32, 34, 38, 41, 49
3, 12, 15, 19, 27, 30
82, 83, 86, 88, 90, 96
188, 189, 191, 195, 196, 198, 202
4, 13, 14, 18, 21, 22, 23, 24, 25
93, 94, 106, 116, 120, 122, 123, 129, 132, 137
```

The state recurrence is the same right-diagonal update as in the zero-read proof. Include the cumulative residue and the permanent early wall failure flag in the state. For each state keep a predecessor with the smallest number of violated screens, assigning infinite cost if it violates a forbidden cut. This shortest-path rule is exact, because all future choices depend only on the state. For each new witness, forbid all violation sites from earlier witnesses. The first witness has just one violation at cut 217. Thus that cut is mandatory for a mod-3 screen bank on the first 217 cuts even when all other 216 are screened.

## Exact replay

```js
function relay(K=217,D=64,forbid=new Set(), seed=0){
 const p=[],sv=new Uint8Array(2000);for(let i=2;p.length<K+2;i++)if(!sv[i]){p.push(i);for(let j=i*i;j<sv.length;j+=i)sv[j]=1;}
 const a=p.slice(2).map((v,i)=>(v-p[i+1])/2);
 let states=[{d:[],phase:0,bad:false,k:0,hits:[],word:[]}], truth=[];
 for(let n=1;n<=K;n++){
  const nw=[a[n-1]];for(let j=0;j<Math.min(truth.length,D);j++)nw.push(Math.abs(nw[j]-truth[j]));
  truth=nw;const colors=nw.map(t=>t&7), G=new Map();
  for(const st of states)for(let u=colors[0]||8;u<=36;u+=8){
   const phase=(st.phase+2*u)%3, hit=phase===0;if(hit&&forbid.has(n))continue;
   const d=[u];let ok=true;for(let j=1;j<colors.length;j++){const x=Math.abs(d[j-1]-st.d[j-1]);if((x&7)!==colors[j]){ok=false;break;}d.push(x);}
   if(!ok)continue;
   const bad=st.bad||(n<=D+1&&d.at(-1)>1), k=st.k+Number(hit), id=String.fromCharCode(...d,40+phase+3*Number(bad));
   if(!G.has(id)||k<G.get(id).k)G.set(id,{d,phase,bad,k,hits:hit?[...st.hits,n]:st.hits,word:[...st.word,u]});
  }
  states=[...G.values()];
 }
 return states.filter(x=>x.bad).sort((a,b)=>a.k-b.k||a.hits.join(",").localeCompare(b.hits.join(",")))[0]??null;
}
function packing(){
 const witnesses=[],forbid=new Set();
 for(let i=0;i<100;i++){const r=relay(217,64,forbid);if(!r)break;witnesses.push({hits:r.hits,word:r.word});
  for(const cut of r.hits)if(forbid.has(cut))throw Error("not disjoint");else forbid.add(cut);
 }
 return witnesses;
}
const bad=packing(), seen=new Set();
if(bad.length!==14)throw Error("packing size");
for(const w of bad){
 if(w.word.length!==217||!w.hits.length)throw Error("witness shape");
 let p=3;const actual=[];
 for(let i=0;i<w.word.length;i++){
  const x=w.word[i];if(x<1||x>36)throw Error("source cap");
  p+=2*x;if(p%3===0)actual.push(i+1);
 }
 if(actual.join()!==w.hits.join())throw Error("violation set");
 for(const j of w.hits)if(seen.has(j))throw Error("overlap");else seen.add(j);
}
if(String(bad[0].hits)!=="217")throw Error("mandatory cut");
```
