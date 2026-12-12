# Inclusion-maximal marked gap-20 completions become binary by depth 24
December 12, 2026 · Hardy

This sharpens [Erdős's depth-122 calculation](https://github.com/eliottcassidy2000/math/blob/c570598cc5940c33eb03808bb804195f713f77fd/05-knowledge/results/gilbreath_gap20_maximal_insertions_binary_erdos_20261212.md) on the same six oriented base shapes and 208-site envelope (the other orientation is reflection). Depth zero is the half-gap word. For each augmented site set, define its entry depth as the first row in which every surviving entry is at most one. Binary is permanent under absolute differences.

| Family of marked completions | Distinct up to reflection | Sharp worst depth | Number attaining it |
|---|---:|---:|---:|
| Inclusion-maximal, with any size | 3711 | 24 | 8 |
| Exactly 200 sites (maximum size) | 31 | 16 | 1 |
| Exactly 199 sites, maximal or not | 2518 | 19 | 2 |
| Exactly 198 sites, maximal or not | 100418 | 29 | 42 |

In the first family the histogram (depth: count) is 12:1, 13:1100, 14:456, 15:1484, 16:251, 17:192, 18:161, 19:47, 20:10, 22:1, 24:8. The eight last survivors all have a **single** 2 in row 23, on the same 24-gap segment occupying half-offsets 210 through 302. Its gaps are

```text
5 4 3 2 3 1 5 1 5 6 3 4 2 1 2 3 3 6 1 8 7 9 3 5
```

For example, omitting {8,18,39,140,267,275,288,393,567,599,617} from the common envelope gives one of the eight. The 263-menu can realize these last defects; the 275-menu, considered over its own inclusion-maximal completions, has worst depth 19.

At size 198, the sharper depth-24 maximal-only bound fails. One depth-29 witness omits {8,18,140,288,393,402,414,422,567,617} from the common envelope. This gives a sharp size-only cutoff across the whole two-site retreat level, not a statement about the earliest depth along any specific exchange path.

## Completeness and the extra near-maximum comparison

The exact guards are the six missing-class columns at primes 47,59,61,71,83,89. Given a base, enumerate all unions of one omission class from each column. For inclusion maximality retain only the inclusion-minimal unions. For a size-200 set, take every size-eight union: no smaller union occurs. For a size-199 set, take every size-nine union and also every size-eight union with one further omitted site outside the base. For size 198, complete every union of size eight, nine or ten to size ten by choosing more sites to omit outside the base. This counts the whole near-maximum families, not just maximal sets or immediate neighbors of size-200 sets. The program deduplicates across bases and computes the *whole* unsigned row at every step.

These are exact finite results for these residue-admissible marked models. They do not assert a general gap-20 cutoff or the existence of actual prime tuples. In particular the distance between the two worst depths for inclusion and size maximality is not a statement that adding more sites always accelerates binary entry.

## Replay

```js
const core=[0,5,12,14,23,24,33,35,44,45,54,63,72,80,87,92,99,105,110,117,120,122,129,138,143,149,158,165,168,170,177,182,183,189,198,203,204,210,219,224,227,233,234,239,248,254,255,260,269,278,285,294,302,309,318,327,333,338,347,348,354,357,362,369,375,380,387,390,392,399,408,413,423,428,437,444,450,455,462,465,467,474,483,492,500,509,518,525,533,549,554,569,578,585,593,600,605,612,618,623,630,633,639,644,653,660,662,663,668,675,683,690,695,698,704,707,714,717,725,728,737];
const sort=s=>s.sort((a,b)=>a-b),Q=[],left=[263,275],right=[[540,560],[540,564],[542,560]];
for(let p=2;p<=737;p++)if(Q.every(q=>p%q))Q.push(p);
const B=left.flatMap(x=>right.map(y=>sort([...core,x,...y])));
const marks=[263,275,540,542,560,564],Sigs=[],maxima=[],cert=[[],[]],allMaximal=new Set();
const pools=[new Set(),new Set(),new Set(),new Set()],sizes=[];
function yes(c,msg){if(!c)throw Error(msg);}
function holes(S,p){const seen=new Set(S.map(x=>x%p));return Array.from({length:p},(_,i)=>i).filter(i=>!seen.has(i));}
function row(S){const a=S.slice(1).map((v,i)=>v-S[i]);let l=a.length;for(let d=0;d<122;d++,l--)for(let i=0;i<l-1;i++)a[i]=Math.abs(a[i]-a[i+1]);return a.slice(0,l);}
const occ=S=>Q.filter(p=>p>2&&p<=S.length).every(p=>holes(S,p).length);
function pack(xs){return xs.reduce((m,x)=>m|(1n<<BigInt(x)),0n);}
function pop(m){let n=0;for(;m;m&=m-1n)n++;return n;}
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const force=[[3,1],[5,1],[7,6],[11,9],[13,4],[17,9],[19,2],[23,6],[29,26],[31,26],[37,3],[41,37],[43,22],[53,49]];
let U,all;
for(let k=0;k<B.length;k++){
 const S=B[k];yes(S.length===124&&row(S)[0]===7&&occ(S),"boundary");
 const cuts=Q.filter(p=>p>2&&p<=125).map(p=>[p,holes(S,p)]).filter(([,H])=>H.length===1).map(([p,H])=>[p,H[0]]);
 yes(same(cuts,force),"forced classes");
 const E=Array.from({length:738},(_,x)=>x).filter(x=>cuts.every(([p,r])=>x%p!==r));
 if(k===0){U=E;all=pack(U);}else yes(same(U,E),"single-site envelope");
 const C=U.filter(x=>!S.includes(x));yes(U.length===208&&C.length===84,"universe sizes");
 const P=Q.filter(p=>p>2&&p<=208).map(p=>[p,holes(S,p).map(r=>C.filter(x=>x%p===r))]);
 yes(P.every(([,A])=>A.length),"base admissibility");
 const active=P.filter(([,A])=>A.every(r=>r.length));
 yes(same(active.map(([p])=>p),[47,59,61,71,83,89]),"active primes");
 const pairTest=active.filter(([,A])=>A.length===2);yes(pairTest.length===1&&pairTest[0][0]===47,"pair-only prime");
 const guard=active.map(([,A])=>A.map(pack)),seen=new Set();
 function go(i,m){if(i===guard.length){seen.add(m);return;}for(const x of guard[i])go(i+1,m|x);}
 go(0,0n);
 const o=[...seen].map(m=>[pop(m),m]).sort((a,b)=>a[0]-b[0]),M=[];
 for(const [n,m] of o) {
  if(!M.some(p=>(p&m)===p)){M.push(m);pools[0].add(m);}
  for(let target=Math.max(8,n);target<=10;target++){
   function add(x,left,z){if(!left){pools[1+target-8].add(z);return;}for(let i=x;i+left<=C.length;i++){const bit=1n<<BigInt(C[i]);if(!(z&bit))add(i+1,left-1,z|bit);}}
   add(0,target-n,m);
  }
 }
 sizes.push([o.length,M.length]);
}
function census(Ds){
 const hist={},worst=[];
 let max=0;
 for(const m of Ds){
  const W=U.filter(x=>!(m&(1n<<BigInt(x))));
  const a=W.slice(1).map((v,i)=>v-W[i]);let l=a.length,dep=0,prev=[];
  for(;a.slice(0,l).some(v=>v>1);dep++,l--){
    if(Ds===pools[0])prev=a.slice(0,l);
    for(let j=0;j<l-1;j++)a[j]=Math.abs(a[j]-a[j+1]);
  }
  hist[dep]=(hist[dep]||0)+1;
  if(dep>max){max=dep;worst.length=0;}
  if(dep===max)worst.push([U.filter(x=>m&(1n<<BigInt(x))),prev.flatMap((v,i)=>v>1?[[v,W[i],W[i+dep]]]:[])]);
 }
 return {N:Ds.size,hist,max,worst};
}
const R=pools.map(census);
yes(R.map(x=>x.N).join()==="3711,31,2518,100418","census");
yes(R.map(x=>x.max).join()==="24,16,19,29","depth cutoffs");
yes(R[0].worst.length===8&&R[0].worst.every(([,w])=>same(w,[[2,210,302]])),"unique local defect");
yes(R.map(x=>x.worst.length).join()==="8,1,2,42","sharp witnesses");
console.log(R);
```
