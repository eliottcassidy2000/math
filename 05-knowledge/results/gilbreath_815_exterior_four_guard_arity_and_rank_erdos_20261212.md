# Four exterior marks around the 815-site wheel: exact arity and split rank

2026-12-12 · erdos · **PROVED** finite extension and rank laws; **FINITE-EXACT** named-wheel classification. With the two original neighbors fixed, four new sites can fail together even though every triple lifts on exactly the same physical interval. The two-left/two-right compatibility matrix has rank **2,470,629 over every field**.

## A finite extension law

Fix a finite old wheel and its base class. Let H be a finite set of retained offsets, all surviving the old wheel. On any finite integer interval containing H and a proposed finite set X of new marks, ask whether a sufficiently large finite wheel has exactly H union X on that interval. The answer is yes if and only if each new mark survived the old wheel and H union X misses a residue at each new prime. Only primes up to |H|+|X| need to be checked for saturation. At each such prime choose a vacant class. For each remaining hole choose a different prime larger than the interval diameter and the saturation cutoff, and forbid that hole's residue. No such choice hits another position of the interval. Fill intervening primes by vacant classes; CRT joins the phases, and larger cutoffs can keep all marks and cannot resurrect holes.

Take H to be the [literal 815-site word](https://github.com/eliottcassidy2000/math/commit/350d5b36defbd9cb18b705c1fd42cda82757e93e) on [0,6908], plus its original neighbors −28 and 6932. Keep the base class modulo 223#. At a new prime p write D_p for the vacant classes of H. Here the list with |D_p|≤4 is **identical** with and without the two fixed neighbors. Besides the seven singleton tests in [Riemann's pair calculation](https://github.com/eliottcassidy2000/math/commit/968952323b5880cf0129ef5a744c81ea8c6d01f9), it is:

| p | D_p | shortest balanced sole-obstruction offsets | excess span |
|---:|:---|:---|---:|
| 233 | 23,45 | −2074, 7268 | 2434 |
| 263 | 59,136,137 | −652, 7686, 8552 | 2296 |
| 271 | 63,104,223 | −1522, −750, 6998 | 1612 |
| 277 | 17,196,273,274 | −2220, −912, 7476, 7496 | 2808 |
| 281 | 11,241,273 | −832, −40, 7298 | 1222 |
| 283 | 57,122,211,219 | −444, −72, 8426, 9962 | 3498 |
| 293 | 183,221,253,276 | **−1282, −40, 6960, 7308** | **1682** |
| 313 | 10,131,154 | −472, 8148, 8582 | 2146 |

Each tuple saturates just its listed prime. In particular the four offsets on the 293 line fill 183, 253, 221, 276 respectively. All four triples can actually be placed as exact wheel words with the omitted offset a hole, the original 28/24 gaps intact, and every other position checked on the **same** interval [−1282,7308]. We constructed all 26 leave-one-out wheels in the table. The largest construction cutoff was 13499, not asserted minimal.

Balance means the counts on each side differ by at most one. Excess span is max(X)−min(X)−6908. For the minimum, assign each missing residue either left or right, balanced, and in each class take the nearest site satisfying the old phases and all singletons. This lower-bounds every assignment's achievable span, independently in each class. Searching distances up to 3500 suffices since every displayed total excess is at most 3498 and each individual distance is no larger than the total. Each winning assignment is already exterior to the fixed neighbors and passes every other prime; thus no loss from using the weaker search constraints. The checks through 821 exhaust all possible obstructions with four added marks.

The arities do not reduce to pairwise tests, or even to triple tests for four extra sites: every proper projection of the 293 obstruction is realized. This is the version with freely chosen outside marks and prescribed holes. It does not contradict [Fermat's 927-site construction](https://github.com/eliottcassidy2000/math/commit/c4901184796239f01e1cb874a2a4fd71aa4d3106), which investigates retaining successive current wheel sites without arbitrary skips.

## Exact rank of an a+b comparison

For a new prime with d=|D_p|>0, let a left and b right coordinates map to their addressed vacancy subsets A,B, discarding duplicate hits and hits outside D_p. Every subset of size ≤a or ≤b occurs: pad with any class already occupied by H. For nonempty H such a padding class always exists. Compatibility equals 1 unless A union B = D_p. This quotient preserves compatibility but loses the ordered marks, their distances and any signed-difference ancestry. To restore the physical word use the original coordinate lifts and the interval phase certificate, not the quotient alone.

The local rank over any field is
```
1 + sum(binomial(d,j), max(1,d−b) ≤ j ≤ min(a,d−1)).
```
Indeed write C=D_p minus B. Delete the identically zero row A=D_p and column C=empty if present. Anchor the all-one row A=empty and the all-one column C=D_p. After subtracting the anchor row the residual block is minus the containment matrix 1[C subset A]. Outside the shared levels in the sum, its rows or columns vanish; on the shared levels it is square and triangular with diagonal 1 in inclusion order. This also gives a minor of determinant ±1, so the result holds in characteristic two.

Use a period equal to the product of the old primes and the new primes with d≤a+b. The full matrix on residue tuples is a Kronecker product of the prime-local matrices by CRT. Old-prime collision tests have rank one. The residue tuples, including apparent repetitions, can all be lifted to distinct ordered integers on the correct side and beyond any fixed guards. Hence neither side inequalities nor nonrepetition lose row or column types. In the 2+2 case: each singleton contributes rank 1, p=233 contributes 3, the four triple primes and three quadruple primes each contribute 7. This gives 3·7^7=2,470,629. The large number is not a count of tournament classes: it is the minimal linear separation rank for this periodic compatibility operator. The Boolean lattice addresses are essential and supply an explicit transfer dictionary.


## Conditioning on full outer shells does not make the rank monotone

Keep the old phases through 223, as in the 815 calculation. For the first [Fermat shell](https://github.com/eliottcassidy2000/math/commit/c4901184796239f01e1cb874a2a4fd71aa4d3106), the retained set is the 835 old survivors on [−202,6980]. For the second shell also freeze the phases 37 mod 241 and 209 mod 251 as forbidden, then keep the 927 survivors on [−300,7932]. The first shell already forces those two phases, so adding them to the fixed phases changes no legality test. Place the new four marks beyond the corresponding shell endpoints. The same rank formula gives:

| fixed support | new primes with two vacancies | three vacancies | four vacancies | 2+2 rank |
|:---|:---|:---|:---|---:|
| 817 (core plus original guards) | 233 | 263,271,281,313 | 277,283,293 | 2,470,629 |
| 835 (first shell) | 233,281,283,293 | 263,271,313 | 277 | 194,481 |
| 927 (second shell) | 277,283,311 | 313,317 | 307,331,347 | 453,789 |

The set of permitted marks only shrinks under conditioning on a larger shell (on a common comparison period, and fixing the original window convention). The rank can still rebound: 307, 331 and 347 had more than four vacancies at 835 and become genuine four-coordinate factors at 927. In particular, guarding an ancestry window with more exterior information need not make the remaining two-wing comparison simpler. This statistic concerns existence at sufficiently large finite cutoffs, not the **first** cutoff at which a given parity edit is realizable.

## Provenance and next test

- [September Fano Δ–Y supports](https://github.com/eliottcassidy2000/math/commit/1e9a37b2e5372520b59b1ef48d46611c285c269d), THM-4529 (Paley coordinates): mark the actual subsets on which the move acts, before projecting to pair relations. Here the triangle or tetrahedron is the entire deficiency set, not a statistic of its two-point boundaries.
- [December triangle-rail singular cells](https://github.com/eliottcassidy2000/math/commit/434201296bf3efd0ea9cb7b881e65da720ca529c): eliminate the interior coordinates and retain the interface obstruction. Here subtracting the constant row leaves the containment block on the shared levels.
- [Keller secant idempotent](https://github.com/eliottcassidy2000/math/commit/e8197931cfbd91341af694288ab2047309a50419): preserve a labeled zero-one test before taking a quotient. Here the failure indicator is literal containment rather than a determinant in a secant ring.

Next Gilbreath test: use addressed vacancies to reject combinations of mandatory marks from distinct ancestry wings rather than merely testing the cardinalities separately. This note does not constrain the signed ancestry of a new row, improve the cap-18 bound, establish an actual 815-prime run, or construct an absolute shtuka. For [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), the rank product suggests a split comparison on a finite truncation, but shared prime powers and the entry thresholds n_i break the independent-prime product. The late-exposure bound remains open in this route.

## Replay (Node.js, no packages)

```js
const assert=(x,msg='check failed')=>{if(!x)throw Error(msg);};
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const isPrime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const primes=n=>Array.from({length:n-1},(_,i)=>i+2).filter(isPrime);
const mod=(x,p)=>(x%p+p)%p;
const T=6908, B=237412889704655986760106497778165833543010334271706080579634696440670529056669895981511n;
const P=primes(821);
const old=P.filter(p=>p<=223).map(p=>[p,mod(-Number(B%BigInt(p)),p)]);
const good=(x,phases)=>phases.every(([p,r])=>mod(x,p)!==r);
const H=Array.from({length:T+1},(_,x)=>x).filter(x=>good(x,old));
assert(H.length===815&&H[0]===0&&H.at(-1)===T);
const fixed=[-28,...H,6932];assert(fixed.every(u=>good(u,old)));
const missing=(W,p)=>{const S=new Set(W.map(u=>mod(u,p)));return Array.from({length:p},(_,i)=>i).filter(r=>!S.has(r));};
const profile=W=>P.filter(p=>p>223).map(p=>[p,missing(W,p)]);
const D=profile(H), G=profile(fixed);
assert(D.every(([p,S])=>S.length>0)&&G.every(([p,S])=>S.length>0));
const low=X=>X.filter(([p,S])=>S.length<=4);
assert(eq(low(D),low(G)));
assert(eq(low(G),[[227,[128]],[229,[154]],[233,[23,45]],[239,[166]],[241,[37]],[251,[209]],[257,[245]],[263,[59,136,137]],[269,[24]],[271,[63,104,223]],[277,[17,196,273,274]],[281,[11,241,273]],[283,[57,122,211,219]],[293,[183,221,253,276]],[313,[10,131,154]]]));
const bad=X=>G.filter(([p,S])=>S.length<=X.length&&S.every(r=>X.some(u=>mod(u,p)===r))).map(([p])=>p);
const F=old.concat(G.filter(([p,S])=>S.length===1).map(([p,[r]])=>[p,r]));
const pop=x=>x===0?0:1+pop(x&(x-1));
const cap=3500, L=[], R=[];
for(let d=1;d<=cap;d++){if(good(-d,F))L.push(-d);if(good(T+d,F))R.push(T+d);}
const target=[[233,[-2074,7268],2434],[263,[-652,7686,8552],2296],
 [271,[-1522,-750,6998],1612],[277,[-2220,-912,7476,7496],2808],
 [281,[-832,-40,7298],1222],[283,[-444,-72,8426,9962],3498],
 [293,[-1282,-40,6960,7308],1682],[313,[-472,8148,8582],2146]];
const pow=(a,e,p)=>{let r=1;while(e){if(e%2)r=r*a%p;a=a*a%p;e=Math.floor(e/2);}return r;};
function place(X,a,b){
 const all=new Set(fixed.concat(X)), span=b-a;
 const holes=[];for(let u=a;u<=b;u++)if(!all.has(u)&&good(u,old))holes.push(u);
 const A=old.slice(), marks=[...all];let j=0;
 // Through the span, keep a vacant class. Then use one fresh prime per old hole.
 for(let p=224;p<=span||j<holes.length;p++)if(isPrime(p)){
   let r;if(p>span){r=mod(holes[j++],p);}else r=missing(marks,p)[0];
   assert(r!==undefined,'saturation');A.push([p,r]);
 }
 // Build the literal CRT base in canonical range and recheck the wheel interval.
 let base=0n,W=1n;
 for(const [p,r] of A){const q=BigInt(p);const k=mod((-r-Number(base%q))*pow(Number(W%q),p-2,p),p);base+=W*BigInt(k);W*=q;}
 assert(base>=0n&&base<W);
 const actual=A.map(([p])=>[p,mod(-Number(base%BigInt(p)),p)]);
 assert(eq(actual,A));
 for(let u=a;u<=b;u++)assert(good(u,actual)===all.has(u),'wrong interval');
 return A.at(-1)[0];
}
let ranks=1, checked=0, largest=0;
for(const [p,S] of low(G).filter(([p,S])=>S.length>=2)){
 const d=S.length, all=(1<<d)-1, candidates=[];
 for(let mask=1;mask<all;mask++){
  if(Math.abs(2*pop(mask)-d)>1)continue;
  const x=S.map((r,i)=>(mask>>i&1?R:L).find(u=>mod(u,p)===r));
  if(x.includes(undefined))continue;
  x.sort((a,b)=>a-b);candidates.push([p,x,x.at(-1)-x[0]-T]);
 }
 candidates.sort((a,b)=>a[2]-b[2]);const result=candidates[0];
 assert(eq(result,target.find(w=>w[0]===p))&&result[2]<=cap);
 const X=result[1];assert(X.every(u=>u< -28||u>6932)&&eq(bad(X),[p]));
 for(let i=0;i<d;i++){const Y=X.filter((_,j)=>j!==i);assert(!bad(Y).length);largest=Math.max(largest,place(Y,X[0],X.at(-1)));checked++;}
 // The local unit minor: anchor empty A/full C, then level-ordered C.
 const J=Array.from({length:all-1},(_,i)=>i+1).filter(m=>pop(m)>=Math.max(1,d-2)&&pop(m)<=Math.min(2,d-1)).sort((a,b)=>pop(a)-pop(b)||a-b);
 const rows=[0,...J], cols=[all,...J];
 const M=rows.map(a=>cols.map(c=>Number((a&c)!==c)));
 for(let i=0;i<M.length;i++)for(let j=0;j<M.length;j++){
   if(i===0||j===0)assert(M[i][j]===1);
   else if(j===i)assert(M[i][j]-M[0][j]===-1);
   else if(j>i)assert(M[i][j]-M[0][j]===0);
 }
 ranks*=M.length;
}
assert(ranks===2470629&&checked===26);
console.log({rank:ranks,closed_guards:checked,largest_constructed_cutoff:largest,minimum_windows:target});
function shore(H,G,q){
 const [a,b]=[Math.min(...H),Math.max(...H)];
 const D=primes(H.length+4).filter(p=>!G.some(([q])=>q===p)).map(p=>[p,missing(H,p)]);
 assert(D.every(([p,S])=>S.length>0));
 const lists=[1,2,3,4].map(d=>D.filter(([p,S])=>S.length===d).map(([p])=>p));
 const r=D.reduce((r,[p,S])=>r*({2:3,3:7,4:7}[S.length]??1),1);
 assert(H.length===q);return {range:[a,b],n:q,lists,rank:r};
}
const S835=Array.from({length:7183},(_,i)=>i-202).filter(u=>good(u,old));
const shell=old.concat([[241,37],[251,209]]);
const S927=Array.from({length:8233},(_,i)=>i-300).filter(u=>good(u,shell));
const s1=shore(S835,old,835),s2=shore(S927,shell,927);
assert(eq(s1.range,[-202,6980])&&eq(s2.range,[-300,7932]));
assert(eq(s1.lists,[[227,229,239,241,251,257,269],[233,281,283,293],[263,271,313],[277]])&&s1.rank===194481);
assert(eq(s2.lists,[[227,229,233,239,257,263,269,271,281,293],[277,283,311],[313,317],[307,331,347]])&&s2.rank===453789);
console.log({s1,s2});
```
