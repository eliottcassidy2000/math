# Frankl 161: the four-active path has no tagged lift and only a 15-column clean boundary

December 12, 2026. **Conditional branch exclusion**, not a stronger universal lower bound for [Long's proposed 161 threshold](https://github.com/long-mathematics/frankl-union-closed-sets/blob/244d20f886663d1b97aa9b6efa704b4b1afaa2cd/research/finite161/README.md). In the stabilized no-triple antichain branch, fix a seven-edge tight direction x, exactly three tight columns x,y,z, and two split projected degree-77 witnesses u,v. If the rank-four witness graph is the four-vertex path and at least one family of tight bases for y,z contains a witness tag, there is no 80-row x-bearing lift for any n≥15. With both families clean, the only remaining case from this cut has n=15, one family supported on the empty inactive bank, and the other on exactly a full and an empty bank.

Use the [lift notation and shell](frankl161_original_lift_budget_five_active_exclusion_erdos_20261211.md) and the [tagged-family lemma and quotient](frankl161_path_plus_edge_all_inactive_splits_excluded_erdos_20261212.md). A basis of y or z omits x and the other tight mark; its family has empty intersection after deleting its own tight mark. A tagged family is one having a basis containing u or v. Each basis has at most one tag. Every tight family contains a clean (untagged) basis. Moreover the union of the active supports of an entire tagged family is independent: a witness plus an active edge would put the joined x-free row in the x-bearing upper ideal even though it lacks the other tight mark, which must be constant on the seven complete edges. These facts from the earlier tagged-family lemma do not depend on the number of active columns.

## The six-bit gate

Take bits 1,2,4,8 on the active path with edge masks 3,5,12, and bits 16,32 on the two witnesses. The six nonempty edge unions have masks 3,5,7,12,13,15. For each such union s, the three masks s+u,s+v,s+u+v have x-bearing lifts in tight trace 00. There are n fixed shell rows, four disjoint witness-free edge lifts, and 18 disjoint rows in trace 00: charge n+22. Every other counted packet has a witness, so never meets the four witness-free lifts.

Write P(b) for the packet table after adjoining the six-bit projection b of a basis. Let A,B be the unions of the individual P(b) for the y and z families. The packet table for adjoining both bases is A∨B (all pairwise ORs): the packet family is union-closed. Conservatively remove from the double layer the projected shell set Q: any tag pattern on the full active mask and both tags on an active co-singleton. These are the masks 31,47,63,62,61,59,55. We may restore distinct physical rows that project into Q but are not shell rows.

Call a group of bases sharing the same inactive trace a bank, and let g count the banks of a family. If a family is tagged, its active support is in a maximal independent pair D, one of 6,9,10. Put p(D)=#{s:s is a nonempty edge union containing D}. At each such s the clean bank supplies all three witness labels, and every other bank supplies at least two labels. This gives at least 2p(D)(g−1) physical repeats beyond the projected table. Only one shell row can be charged against this repeat count in a singleton tight trace. A tagged family needs at least two banks: a clean basis has at most two active points, so rank at least four forces it to use an inactive point, which some other basis omits. Thus charge |A|+2p(D)−1, and at least two further rows if g≥3.

For a clean family, g≥2 buys at least two rows beyond |A| (three repetitions of the full-active labels per extra bank, less one shell), and at least three more if g≥3. If g=1 its inactive trace is empty, and its projected bases are active co-singletons or the full active mask, by the rank floor. Separation forces all four active co-singletons as bases. In particular its projected table is fixed (15 rows), with no singleton shell overlap.

The finite mask comparison minimizes |A|+|B|+|(A∨B)∖Q| plus the singleton increments just described (two banks assumed in each multi-bank family). The results:
```text
clean one bank + tagged: 39
clean multi-bank + tagged: 41
both tagged:              42
```
The thresholds exclude a lift as soon as this charge plus refinements reaches 44, since n+22+44≥81. The enumeration retains both a mandatory clean basis and, where required, a tagged basis. The finite search follows one unfulfilled obligation at a time: cover an unomitted bit, or include the missing type of basis. Any actual basis family admits such an ordered subfamily, and adding more bases cannot decrease a table charge. No antichain condition is imposed on the selected basis masks.

## Restore the inactive layer or run a two-bank replay

For two actual inactive bank traces on each side there are four union traces, with repetitions. Every inactive coordinate is absent from at least one such union because each side has empty intersection, so one union omits at least two coordinates (there are n−9≥6 inactive points). At that union the full-active uv row is non-shell. Whenever a double union trace is nonfull and at least one paired basis is clean, a full-active singleton-tag row is also non-shell. The latter and the preceding uv row are distinct, even if their inactive traces coincide.

* **Both tagged.** If either has ≥3 banks, the base score 42 already gets the two extras. Otherwise there are two banks each. If a combo involving a clean basis has nonfull union, restore both rows just described. Otherwise a bank containing a clean basis combines to the full inactive trace with *every* opposite bank. Intersecting those unions shows the clean bank itself is full. The second bank is then empty by separation. Both sides are now full/empty, and the exact two-bank charge is at least 52.
* **Clean with multiple banks and tagged.** Three or more banks on either side yield at least two extras, plus a nonfull double trace restores a singleton-tag row, for 44 or more. With two banks each, if there are two distinct nonfull union traces, restore one singleton-tag row per trace plus the full-active uv row missing at least two coordinates. If there is only one distinct nonfull trace, it must be empty: the intersection of all four union traces is empty. Two empty banks produce it, and the other bank on either side must then be full. The exact full/empty charge is at least 47.
* **Clean with one bank and tagged.** At any nonfull tagged-bank trace choose one tagged-family basis there (it may itself be clean). Use its full-active packet and use two clean active co-singletons, omitting active points outside the chosen basis's support; each has a packet with that same co-singleton and both tags, as a path edge avoids the omitted point. Restoring the full-active singleton tag and the two active co-singleton uv rows buys three. If the inactive trace omits at least two points, the full-active uv row also restores, for four. This buys enough if the tagged side has ≥3 banks (two extra singleton rows), or if it has two nonfull banks (distinct restoration traces). Otherwise the two tagged-side banks are full and empty; exact charge is at least 49.

In the full/empty replay rank forces a tagged empty-bank basis to be a maximal independent pair plus one tag. A clean empty-bank basis is an active co-singleton or full active. The full bank may use every allowed projection and must contain a clean basis if tagged. Check joint omission across both banks. Compute the singleton charge as the sum of the two table sizes less one shell row. In the double layer only the full/full, full/empty and empty/full packet outputs share the full bank; their union loses Q. The empty/empty packet outputs lose no shell rows. This is a physical inactive-trace calculation, not a marginal gain inferred from the six-bit mask counts.

## Both-clean boundary

Without singleton increments, the same six-bit gate gives clean/clean minimum 38. Two one-bank families force 15 rows in each of the three layers, since their common double table is the same 15 masks, all with empty inactive trace. If both are multi-bank, the singleton repeats already bring the score to 42; a third bank gives at least three more, and otherwise one double union trace omitting at least two inactive points restores all three full-active tag rows. If exactly one family has one bank, the score before double refunds is 40; three or more banks in the other family bring it to 43 and any nonfull trace restores both full-active singleton tags. With two banks on the other side, if both are nonfull they each restore these two physical rows, since the one-bank side has empty trace. The remaining configuration is precisely a one-bank clean side against a full/empty clean side. Its physical charge is at least 43 (485 output pairs for the full/empty side; minimum in four). This leaves n=15 at equality, not a feasible 161-row family. No inference is made for the claw, matching or other global branches.

Archive prompts: [March tournament tetrad](https://github.com/eliottcassidy2000/math/commit/0979d968b6d52186e71f026113b8e97042bd8894) suggested carrying the inactive-bank coordinate alongside the projected family; [July cross-shell finite emptiness](https://github.com/eliottcassidy2000/math/commit/5cdee166bfad1d2f5ba3dd43d6fa9c01e3214c1d) suggested using a finite exact gate after shell elimination; [September landing multiplicity](https://github.com/eliottcassidy2000/math/commit/1ad2808516b37550a1fa8125e2fc719182c637b2) suggested counting multiple landings in one trace instead of forgetting them. These are method prompts, not transferred theorems.

## Exact replay

Node or browser JavaScript. Wrap each displayed body in a function and run it; it either returns the indicated minima or throws.

```js
const E=[3,5,12];
const pop=x=>{let c=0;for(;x;x&=x-1n)c++;return c},bit=x=>1n<<BigInt(x);
const L=new Set([0]),SHELL=[31,47,63,62,61,59,55].reduce((a,x)=>a|bit(x),0n);
for(const e of E)for(const m of [...L])L.add(m|e);L.delete(0);
const pack=b=>[...L].reduce((c,s)=>c|bit(s|b|16)|bit(s|b|32)|bit(s|b|48),0n);
function tables(R,tagged,max,one=false){
 const outs=new Map(),seen=new Set();
 const Bs=Array.from({length:48},(_,a)=>a).filter(a=>(a&15&R)===(a&15)&&(tagged||a<16)&&(!one||[7,11,13,14,15].includes(a))).map(a=>[a,pack(a)]);
 function go(om,gen,tag,cl,sel){
   if(pop(gen)>max)return;
   const k=om+":"+gen+":"+tag+":"+cl;if(seen.has(k))return;seen.add(k);
   if(om===63&&tag&&cl){outs.set(gen,sel);return}
   const first=(63^om)&-(63^om);
   for(const [a,g] of Bs)if((first&&!(a&first))||(!tag&&a>=16)||(!cl&&a<16))go(om|(63^a),gen|g,tag||a>=16,cl||a<16,sel.concat(a));
 }
 go(0,0n,!tagged,false,[]);
 return [...outs].map(([S,bs])=>({S,bs,R,n:pop(S),m:Array.from({length:64},(_,i)=>i).filter(i=>S&bit(i))}));
}
const unique=rows=>[...new Map(rows.map(o=>[o.S+":"+o.R,o])).values()];
const C=unique(tables(15,false,60)),R=Array.from({length:16},(_,i)=>i).filter(r=>E.every(e=>(e&r)!==e));
const Rmax=R.filter(r=>!R.some(q=>q!==r&&(q&r)===r)),T=unique(Rmax.flatMap(r=>tables(r,true,60)));
function min(A,B){
 let best=Infinity,n=0,at;
 for(const b of B){
  const q=Array.from({length:64},(_,i)=>b.m.reduce((s,j)=>s|(bit(i|j)&~SHELL),0n));
  for(const a of A){
   const p=r=>[...L].filter(s=>(s&r)===r).length;const x=(a.R!==15?2*p(a.R)-1:0)+(b.R!==15?2*p(b.R)-1:0);const c=a.n+b.n+x;if(c>best)continue;
   let u=0n;for(const m of a.m){u|=q[m];if(c+pop(u)>best)break;}
   const score=c+pop(u);
   if(score>best)continue;
   if(score<best){best=score;n=0;at=[a.bs,b.bs,a.n,b.n,pop(u),a.R,b.R,x];}
   n++;
  }
 }
 return {best,n,at};
}
const CT1=min(unique(tables(15,false,60,true)),T).best;
const CT2=min(C,T).best+2;
const TT=min(T,T).best;
const CC=min(C,C).best;
if([CT1,CT2,TT,CC].join()!=="39,41,42,38")throw Error("gate");
return {CT1,CT2,TT,CC};
```

```js
const bit=x=>1n<<BigInt(x),pop=x=>{let k=0;for(;x;x&=x-1n)k++;return k};
const L=[3,5,7,12,13,15],SHELL=[31,47,63,62,61,59,55].reduce((a,x)=>a|bit(x),0n);
function P(b){return L.reduce((a,s)=>a|bit(s|b|16)|bit(s|b|32)|bit(s|b|48),0n)}
function ext(A){return Array.from({length:64},(_,i)=>i).filter(i=>A&bit(i))}
function or(A,B){let z=0n;for(const a of ext(A))for(const b of ext(B))z|=bit(a|b);return z}

const sidx=(u)=>31-Math.clz32(u&-u);
function subs(Bs) {
 const n=1<<Bs.length,table=Array(n).fill(0n),inter=new Uint8Array(n),cl=new Uint8Array(n);
 inter[0]=63;
 for(let i=1;i<n;i++){const a=Bs[sidx(i)],j=i&(i-1);table[i]=table[j]|P(a);inter[i]=inter[j]&a;cl[i]=cl[j]||a<16;}
 return {table,inter,cl};
}
function banks(F,E,tagged){
 const M=new Map,fs=subs(F),es=subs(E);
 for(let e=1;e<es.table.length;e++)for(let f=1;f<fs.table.length;f++){
  if((fs.inter[f]&es.inter[e])||(tagged&&!fs.cl[f]))continue;
  const full=fs.table[f],empty=es.table[e],key=full+':'+empty;
  if(!M.has(key))M.set(key,{full,empty,single:pop(full)+pop(empty)-1});
 }
 return [...M.values()];
}

const all=Array.from({length:16},(_,i)=>i),clean=[7,11,13,14,15].reduce((z,b)=>z|P(b),0n);
const G=banks(all,[7,11,13,14,15],false);
const tags=[6,9,10].flatMap(R=>banks(all.filter(x=>(x&R)===x).flatMap(a=>[a,a+16,a+32]),[R+16,R+32],true));
let ct=Infinity,ct2=Infinity,tt=Infinity,tested=0;
for(const b of tags){
 const qF=Array.from({length:64},(_,i)=>ext(b.full).reduce((z,j)=>z|bit(i|j),0n));
 const qE=Array.from({length:64},(_,i)=>ext(b.empty).reduce((z,j)=>z|bit(i|j),0n));
 const evalOr=(a,q)=>ext(a).reduce((z,i)=>z|q[i],0n);
 ct=Math.min(ct,pop(clean)+b.single+pop(evalOr(clean,qF)&~SHELL)+pop(evalOr(clean,qE)));
 for(const [A,old] of [[G,ct2],[tags,tt]]){
  for(const a of A){
   const bound=A===G?ct2:tt;if(a.single+b.single>=bound)continue;
   const f=(evalOr(a.full,qF)|evalOr(a.full,qE)|evalOr(a.empty,qF))&~SHELL;
   const price=a.single+b.single+pop(f)+pop(evalOr(a.empty,qE));tested++;
   if(A===G)ct2=Math.min(ct2,price);else tt=Math.min(tt,price);
  }
 }
}
if([ct,ct2,tt,G.length,tags.length].join()!=="49,47,52,485,267")throw Error("physical");
let cc=Infinity,ccCount=0;
for(const b of G){
 const price=pop(clean)+b.single+pop(or(clean,b.full)&~SHELL)+pop(or(clean,b.empty));
 if(price<cc){cc=price;ccCount=0;}
 if(price===cc)ccCount++;
}
if(cc!==43||ccCount!==4)throw Error("clean boundary");
return {ct,ct2,tt,tested,cc,ccCount};
```
