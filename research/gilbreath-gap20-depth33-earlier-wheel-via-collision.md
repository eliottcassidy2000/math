# A deeper gap-20 defect can enter the wheel at a smaller prime

The [14 sharp 197-site boards and 14 sharp 196-site boards](https://github.com/eliottcassidy2000/math/commit/4790481ff676d34d6e18b1b93105070717447de1) have binary-entry depths 33 and 34. Their first exact wheel addresses have the following guard budgets. All seven seeds have the same table; all sites below are half-offsets. Only these extremal boards are classified here, not all wheel images at these cutoffs.

| Size | Which of 393 or 395 is omitted | Minimum extra primes beyond 89 | First full wheel | Minimum assignments at that first wheel |
|---:|---:|---:|---:|---:|
| 197 | 393 | 2 | 101# | 1 |
| 197 | 395 | 3 | 113# | 1 |
| 196 | 393 | 3 | 113# | 2 |
| 196 | 395 | 4 | 131# | 6 |

The surprising arrow is **depth 29 at 109# → depth 33 at 101#** on the 393 branch. At size 198, 494 is retained, so prime 101 cannot protect omission 393. Deleting 494 both deepens the defect and unlocks the class `393 ≡ 494 ≡ 90 mod 101`. That one class supplies both omissions. The other guard is prime 97 for 425. This is a specific reversal for a board and its child, not a claim about a monotone or nonmonotone global extremal function as the wheel grows.

## Two prime budgets from one pair difference

The 89-wheel has exactly one possible omission *set* contained in each target mask, namely its eight-site seed. It can have more than one address; the computation here retains the set, not its address multiplicity. Thus the residue choices still need to cover {a,425,494} or {360,a,425,494}. Two distinct sites are in the same class of a prime p only if p divides their difference. Among these required pairs the only difference with a prime divisor above 89 is 494−393=101. In particular 494−395=99 and 494−360=134 supply no such prime. This proves the minimum guard lower bounds over arbitrarily large primes. There can be no other two-site class that reduces these budgets.

Through each asserted terminal prime, enumerate compatible classes, processing each prime just once. The first two rows have uniquely forced effective assignments: `97:425, 101:393+494` or `97:425, 109:494, 113:395`. For size 196 on the 393 branch, keep `101:393+494`, add `113:360`, and use 97 or 109 for 425. For the 395 branch, 395 and 360 can use 113 and 131 in either order. The remaining guards can be selected as (prime for 425, prime for 494) = (97,109), (97,127), or (109,127). These are effective assignments only: a prime that does not supply an omission can use a harmless class. All choices are in the marked residue model; no claim of prime occurrences is made.

## Three archive connections

- [Sundaram's fence grids](https://github.com/eliottcassidy2000/math/commit/cdd1d59640afc802a0ba9ae0ab3351b04564ea4f/01-canon/theorems/THM-4505-small-graphs-encoding-arithmetic-square-sum-zigzag-fences-collatz-alphabet.md) suggested testing a literal divisibility condition before searching. Here the single difference 101 proves the global lower bound and explains the early lift.
- [Fano/non-Fano mask register](https://github.com/eliottcassidy2000/math/commit/2b87bcca1ea4b00ed8e521de00133153f2043bb5) suggested carrying the same marked support through several local tests. The witness census keeps 393 and 494 in the same class, never as two choices of 101.
- [The guarded residue holes for Erdős #32](https://github.com/eliottcassidy2000/math/commit/ee515ead740cdbb2bdb53b86630242a71d89abf5) suggested testing which omitted sites a class actually seals. Guarding a pair is possible here only once both coordinates are outside the retained support.

## Replay

Take [Hardy's envelope constants and helpers](https://github.com/eliottcassidy2000/math/commit/99245c5f75643d7761adfd3a8b39ab7a59d0ded2) before `let U,all;`, excluding that line, then append:
```js
const U=Array.from({length:738},(_,i)=>i).filter(i=>force.every(([p,r])=>i%p!==r));

const H=[18,140,288,402,414,567,617];
const D=[...[8,297,353,527,557,729].map(t=>[...H,t]),[39,222,288,402,414,527,588,617]];
const expected={"393:0":[101,2,1],"395:0":[113,3,1],"393:1":[113,3,2],"395:1":[131,4,6]};
const recover=(S,a,f)=>{
 const Y=[a,425,494,...(f?[360]:[])], T=[...S,...Y], n=T.length, full=(1<<n)-1;
 const ids=new Map(T.map((x,i)=>[x,1<<i]));
 function classes(p){
  const M=new Int32Array(p);for(const x of U)if(M[x%p]>=0)M[x%p]=ids.has(x)?M[x%p]|ids.get(x):-1;
  return [...M].filter(v=>v>=0);
 }
 let Z=new Set([0]);
 for(const p of Q.filter(q=>q>2&&q<=89)){
  const C=classes(p);Z=new Set([...Z].flatMap(z=>C.map(v=>z|v)));
 }
 if(Z.size!==1||!Z.has(255))throw Error("precursor");
 const pmax=expected[a+":"+f][0],needed=(full^255), L=Y.length-(a===393);
 const opts=Q.filter(p=>p>89&&p<=pmax).map(p=>[p,classes(p).map(m=>m&needed).filter(Boolean)]);
 let first=0,count=0;const comb=new Set();
 function walk(i,c,k,cap,rows){
  if(k>L)return;
  if(i===opts.length){
   if(c===needed&&k===L){
    if(!first||cap<first){first=cap;count=0;comb.clear();}
    if(cap===first){count++;comb.add(rows.map(([p,m])=>[p,Y.filter(y=>m&ids.get(y)).join("+")].join(":")).join(" "));}
   }return;
  }
  const [p,C]=opts[i];walk(i+1,c,k,cap,rows);
  for(const m of C)walk(i+1,c|m,k+1,p,[...rows,[p,m]]);
 }
 walk(0,0,0,0,[]);
 const W=U.filter(x=>!ids.has(x)),G=W.slice(1).map((x,i)=>x-W[i]);
 let d=0;while(G.some(x=>x>1)){
  for(let i=1;i<G.length;i++)G[i-1]=Math.abs(G[i-1]-G[i]);
  G.pop();d++;
 }
 if(d!==33+f||String([first,L,count])!==String(expected[a+":"+f]))throw Error("threshold");
 return [...comb].sort();
};
const found={};
for(const S of D)for(const a of [393,395])for(const f of [0,1]){
 const k=a+":"+f,C=recover(S,a,f);
 if(found[k]&&String(found[k])!==String(C))throw Error("seed dependence");
 found[k]=C;
}
console.log(found);
```
