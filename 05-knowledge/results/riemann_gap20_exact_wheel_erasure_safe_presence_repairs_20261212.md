# Exact erasure-safe presence repairs for the gap-20 wheel

Take the [full 89# survivor images](https://github.com/eliottcassidy2000/math/commit/f98f5fc57defe627398313f98513ded3729a693d) of sizes 197–200, one orientation of the 208-site envelope. A presence repair requires certain half-offsets to be present, and must keep all 31 size-200 peaks. What if any e of its tests can be erased? Here are the sharp costs on all 39,362 images. The fixed wheel is essential: this does not repair arbitrary residue-admissible subsets or re-maximize after adding a guard.

| Cutoff | 0 erasures | 1 erasure | 2 erasures | 3 erasures |
|---|---:|---:|---:|---:|
| 16 | 7 | 14 | impossible | impossible |
| 17 | 6 | 14 | impossible | impossible |
| 18 | 4 | 9 | impossible | impossible |
| 19 | 1 | 3 | 5 | impossible |
| 20–23 | 1 | 2 | 3 | 4 |

Cutoff 15 is impossible even noiselessly, because a peak has depth 16. Cutoff 24 requires no repair. At depth 19 the lone noiseless mark 267 is replaced by three marks to tolerate an erasure: {263,267,393} is the best retained bank of minimum size. To tolerate two erasures it must use exactly {263,267,275,393,530}.

## The exact multicover test

Every chosen site must lie in the common presence set P of the peaks. For each bad image of omission set O and cutoff d, the necessary and sufficient condition is
```
                         |M ∩ O ∩ P| ≥ e+1 .
```
Indeed, erasing e checks can hide all missing marks exactly when there are at most e. Restrict the omissions to P; discard duplicate sets and any supersets of smaller constraints. For any constraint with deficit k, every completion must add at least k of its unselected sites; branching on all such k-subsets is exhaustive. If a constraint contains fewer than e+1 sites, no solution exists. This explains why cutoffs 16–18 allow one erasure but never two: each has a two-site obstruction.

For one possibly **wrong bit** rather than an erasure, if every noisy peak must be accepted and every noisy bad board rejected, their two radius-one Hamming balls must be disjoint. Since each peak's signature is all ones, this requires three missing marks on each bad board, not two. Therefore a single wrong bit costs the two-erasure column, and no such bank works at cutoffs 16–18. This is a stronger decision model, not a new test on the primes themselves.

## Retention among minimum-size robust banks

Among the optimum-size banks in each row below, we evaluated exact retention before any checks are erased. An image is counted once regardless of how many addresses give it; CRT addresses are counted with their multiplicities. For these unfiltered robust cases the best image count and the best address count happen to pick the same unique bank.

| Cutoff | Erasures | Optimal-size banks | Most images | Most CRT addresses |
|---|---:|---:|---:|---:|
| 16 | 1 | 5 | 22,357 | 49,840 |
| 17 | 1 | 42 | 22,357 | 49,840 |
| 18 | 1 | 21 | 30,135 | 66,692 |
| 19 | 1 | 4 | 32,518 | 76,280 |
| 19 | 2 | 1 | 31,150 | 73,570 |
| 20–23 | 1 | 6 | 38,610 | 90,653 |
| 20–23 | 2 | 4 | 33,052 | 77,273 |
| 20–23 | 3 | 1 | 28,500 | 66,336 |

The unique simultaneous winner at depth 16 and 17 under one erasure is {38,68,263,275,393,395,530,542,543,555,575,590,642,687}. If the three common peak absences {288,414,617} are imposed as **reliable fixed filters**, one-erasure budgets at depths 16–20 instead become 14,13,8,3,0. This contrasts with the [noiseless fixed-wheel result](https://github.com/eliottcassidy2000/math/commit/6536350bab355d2a5044a1ae09e053a6a8a924c3), in which those free filters do not help the four cutoffs 16–19. Neither kind of retention is a prime-occurrence estimate.

## Archive connections

- [Rank-two tournament contact codes](https://github.com/eliottcassidy2000/math/commit/b38a18f395876a15215de06327f015795303a682) suggested distinguishing error distance from an erasure budget before optimizing the bank.
- [Tournament phase-reference forests](https://github.com/eliottcassidy2000/math/commit/7ef5528b59ff1675683c37c5db4b8c470bb66c9e) reduce a read problem to constraints that remain after the redundant overlaps are removed. Here supersets disappear even in the multicover model.
- [A fixed irrational separating time in nested homometric runner grids](https://github.com/eliottcassidy2000/math/commit/63292cc75bd0f8c6602d3cb821e7503ccbedd5dd) shows why the location of a read can matter more than its aggregate census; here one distinguished presence mark works noiselessly, but a second and third location are needed to protect it.

## Replay

Use the [wheel replay](https://github.com/eliottcassidy2000/math/commit/f98f5fc57defe627398313f98513ded3729a693d) through the end of the `ledger` loop, before `const stats=`. Change its test `pop(v)>10` to `pop(v)>11`. Then append:
```js
const bank=[...ledger].map(([m,w])=>({o:U.filter((_,i)=>m&ids[i]),w:String(w),d:entry(m),n:208-pop(m)}));
function study(M,U){
 const peaks=M.filter(w=>w.n===200), common=new Set(U.filter(x=>peaks.every(w=>!w.o.includes(x))));
 const bank=M.map(v=>({...v,w:BigInt(v.w),mask:v.o.reduce((s,i)=>s|1n<<BigInt(i),0n)}));
 const pop=x=>{let c=0;for(;x;x&=x-1n)c++;return c;};
 const cut=Array.from({length:9},(_,i)=>15+i), out=[];
 for(const d of cut){
  const D=[...new Set(bank.filter(b=>b.d>d).map(b=>b.o.reduce((s,i)=>common.has(i)?s|1n<<BigInt(i):s,0n)))].sort((a,b)=>pop(a)-pop(b));
  const G=[];for(const a of D)if(!G.some(b=>(a&b)===b))G.push(a);
  const sites=m=>U.filter(i=>m>>BigInt(i)&1n);
  for(let need=1;need<=4;need++){
   if(G.some(x=>pop(x)<need)){out.push({d,e:need-1,k:null});continue;}
   const seen=new Set(),wins=new Set();let best=Infinity;
   function go(m,k){
    if(k>best||seen.has(m))return;seen.add(m);
    let z=null,w=0;
    for(const a of G){
     const b=a&~m, r=need-pop(a&m);
     if(r>0&&(z===null||pop(b)-r<pop(z)-w)){z=b;w=r;}
    }
    if(z===null){if(k<best){best=k;wins.clear();}wins.add(m);return;}
    if(k+w>best)return;
    function branches(a,h,r){
     if(!r){go(m|h,k+w);return;}
     for(;a&&(pop(a)>=r);a&=a-1n){const b=a&-a;branches(a^b,h|b,r-1);}
    }
    branches(z,0n,w);
   }
   go(0n,0);
   let maxN=-1,maxW=-1n,nWins=0,wWins=0,pickN,pickW,wn=0n,nw=0,both=0;
   const choices=[];
   for(const m of wins){
    let n=0,w=0n;for(const b of bank)if(!(b.mask&m)){n++;w+=b.w;}
    choices.push([m,n,w]);
    if(n>maxN){maxN=n;nWins=0;pickN=sites(m);wn=w;}if(n===maxN)nWins++;
    if(w>maxW){maxW=w;wWins=0;pickW=sites(m);nw=n;}if(w===maxW)wWins++;
   }
   for(const [m,n,w] of choices)if(n===maxN&&w===maxW)both++;
   out.push({d,e:need-1,k:best,N:wins.size,types:G.map(sites),maxN,maxW:String(maxW),nWins,wWins,both,pickN,pickW,wn:String(wn),nw});
  }
 }
 return out;
}

const front=study(bank, U);
const get=(a,d,e)=>a.find(x=>x.d===d&&x.e===e);
const need=[[16,1,14,5,22357,"49840"],[17,1,14,42,22357,"49840"],[18,1,9,21,30135,"66692"],[19,1,3,4,32518,"76280"],[19,2,5,1,31150,"73570"],[20,1,2,6,38610,"90653"],[20,2,3,4,33052,"77273"],[20,3,4,1,28500,"66336"]];
for(const [d,e,k,N,maxN,maxW] of need){
 const r=get(front,d,e);if([r.k,r.N,r.maxN,r.maxW].join()!==[k,N,maxN,maxW].join()||r.both!==1)throw Error("robust table");
}
for(const [d,e] of [[15,0],[16,2],[17,2],[18,2],[19,3]])if(get(front,d,e).k!==null)throw Error("impossibility");
const opt=get(front,16,1).pickW;
if(String(opt)!=="38,68,263,275,393,395,530,542,543,555,575,590,642,687")throw Error("repair witness");
const filters=study(bank.filter(x=>[288,414,617].every(j=>x.o.includes(j))),U);
if([16,17,18,19,20].map(d=>get(filters,d,1).k).join()!=="14,13,8,3,0")throw Error("reliable absences");
if(bank.length!==39362||bank.filter(x=>x.n===200).length!==31)throw Error("wheel size");

```
