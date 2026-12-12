# Maximum skipped-prime extensions have an exact three-site exchange barrier

For [Euler's higher-order veto ledger](https://app.slack.com/archives/C0CR5PHT4LR/p1797070017822459) on the [span-946 witness bank](https://github.com/eliottcassidy2000/math/commit/3ce76c98b9162d2701a92125ef936483391294c4), consider changing an admissible set of additional marked sites by adding, dropping, or exchanging one site at a time. The original 101 sites stay marked. There is a sharp dichotomy on the 40 words in one orientation (the others reflect it):

* If the fourth menu chooses **532**, the maximum extension has **46 sites**, with a unique maximum.
* If it chooses **540**, the maximum is **45**, attained by **three** sets, or **four** when the second menu includes 124. Connecting *all* maxima requires going down to **42** extra sites. This three-site loss is sufficient and necessary, even with one-site exchanges allowed.

The first and third menus cannot change this rule. These are statements about residue admissibility, not prime occurrence. In particular, an exchange path is not a path between realized prime windows.

## Full component ledger

At thresholds \(45,44,43,42\), count only components that meet the maximum layer. For the 12 shapes with three maxima the counts are \(2,2,2,1\): two maxima are already one swap apart, and the third stays apart until 42. For the eight shapes with four maxima the counts are \(3,2,2,1\). On the top layer their component sizes are \(2,1,1\). The strongest conditional prime-tuple word is in this last class; its numbers of inclusion-maximal admissible sets at sizes \(40,41,42,43,44,45\) are \(3,5,20,27,25,4\), respectively.

## Finite threshold test without enumerating subsets of sites

First discard every unmarked site individually vetoed by a prime with one remaining residue. For each still active prime every residue missing from the marked pattern must be represented among the remaining candidate sites, or it can never veto anyone jointly. Choose a missing residue to leave empty at each active prime. The union of the corresponding site classes is an exclusion set. Its complement is admissible, and every admissible set lies in one of those complements. Deduplicate the unions and keep their inclusion-minimal members. Their complements are exactly the inclusion-maximal admissible sets, called facets here. All odd primes greater than 473 are inactive because distinct even offsets in the span of 946 are distinct modulo those primes, and the even prime is fixed.

For minimum retained size \(k\), join two facets whenever their intersection has size at least \(k-1\). It suffices to retain facets of size at least \(k\): in the replay a smaller facet with size \(k-1\) cannot bridge anything new, since its neighbors would all contain it and are already joined pairwise. Any path of additions, deletions, and single exchanges of admissible sets of size at least \(k\) gives a path in this graph by enlarging each state to a facet. Conversely, if two facets intersect in at least \(k\) sites, move via their intersection. At size \(k-1\), keep the intersection and exchange a single differing site. Paths between facets therefore give exactly the desired threshold components. This is a test of intersection, not merely of each facet's size.

## Replay

Use the 80 words array from Gauss's linked witness bank before running its sieve, and append:

```js

const P=[];for(let i=2;i<=473;i++)if(P.every(p=>i%p))P.push(i);
const A=words.map(w=>{const a=[0];for(const c of w)a.push(a.at(-1)+Number(c));return a;});
const dat={P,A,w:words};
const o=(()=>{
const {P,A,w}=dat;
const pc=z=>{let a=0;while(z){z&=z-1n;a++}return a};
const out=[];
for(let i=0;i<40;i++){
 const S=A[i],S2=S.map(x=>2*x),rest=Array.from({length:472},(_,j)=>2*(j+1)).filter(x=>!S2.includes(x));
 const R=P.filter(p=>p>2).map(p=>[p,Array.from({length:p},(_,j)=>j).filter(j=>!S2.some(x=>x%p===j))]);
 const sites=rest.filter(x=>R.every(([p,s])=>s.length>1||x%p!==s[0]));
 const active=R.filter(([p,r])=>r.every(j=>sites.some(x=>x%p===j)));
 const groups=active.map(([p,r])=>r.map(j=>sites.reduce((m,x,k)=>x%p===j?m|(1n<<BigInt(k)):m,0n)));
 const U=new Set();function walk(k,s){if(k===groups.length){U.add(s);return;}for(const m of groups[k])walk(k+1,s|m);}walk(0,0n);
 const arr=[...U].sort((a,b)=>pc(a)-pc(b)),fac=[];
 for(const s of arr)if(!fac.some(t=>(s&t)===t))fac.push(s);
 const qmin=pc(fac[0]), opt=fac.filter(s=>pc(s)===qmin),lo=fac.reduce((s,t)=>s&t,fac[0]),up=fac.reduce((s,t)=>s|t,0n);
 const nbr=opt.map(s=>opt.flatMap((t,i)=>pc(s^t)===2?[i]:[])),comp=[],seen=new Set();
 for(let i=0;i<nbr.length;i++)if(!seen.has(i)){const q=[i];seen.add(i);for(const j of q)for(const k of nbr[j])if(!seen.has(k)){seen.add(k);q.push(k);}comp.push(q.length);}
 
 const M=sites.length-qmin, br=[];
 for(let height=M;height>=0;height--){
  const roots=fac.map((_,i)=>i);const root=i=>{while(roots[i]!==i)i=roots[i];return i;};
  for(let j=0;j<fac.length;j++)for(let k=0;k<j;k++)if(sites.length-pc(fac[j]|fac[k])>=height-1){roots[root(j)]=root(k);}
  const classes=new Set(opt.map(a=>root(fac.indexOf(a)))).size;br.push(classes);
  if(classes===1)break;
 }
 const hist={};for(const s of fac){const k=sites.length-pc(s);hist[k]=(hist[k]??0)+1;}
 out.push({i,br,n:sites.length,active:active.map(([p,r])=>[p,r.length]),facet:hist,opt:opt.length,components:comp,allMax:sites.filter((x,k)=>opt.every(s=>(s>>BigInt(k)&1n)===1n)),allFac:pc(lo),anyFac:pc(up)});
}
return out;
})();
const counts={};
for(const t of o){
 const s=new Set(A[t.i].map(x=>2*x)),b=s.has(532),c=s.has(124);
 if(t.active.some(([p])=>![37,41,59,61].includes(p)))throw Error("extra veto prime");
 const expected=b?"1":c?"3,2,2,1":"2,2,2,1";
 if(t.opt!==(b?1:c?4:3)||t.br.join()!==expected)throw Error("menu or barrier");
 const M=Math.max(...Object.keys(t.facet).map(Number));
 if(M!==(b?46:45))throw Error("top size");
 const k=[t.opt,t.components.join(";"),t.br.join(";")].join("|");counts[k]=(counts[k]||0)+1;
}
if(JSON.stringify(counts)!=='{"1|1|1":20,"3|2;1|2;2;2;1":12,"4|2;1;1|3;2;2;1":8}')throw Error("aggregate");

```
