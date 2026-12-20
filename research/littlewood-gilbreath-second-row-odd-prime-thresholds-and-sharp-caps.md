# The first odd-prime thresholds in Gilbreath's second normalized row

Put g_i=(p_(i+1)−p_i)/2 for consecutive odd primes. In the second normalized difference row, a run divisible by an odd prime q has two very different forms depending on whether zeros count. This note gives all-height sharp admissible ceilings at ten small caps, and a **uniform theorem for every odd prime** at the first two caps allowing positive multiples. Neither result addresses the prime-2 integer wall. See [the local projection atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/c0b6151cc032ca8c911eb93fbc7abbc260caedbc/abstract-concepts/finite-difference-local-projection-hull.md) for why a direct unsigned Pascal stencil mod odd q would give a false model, and [the positive third-row study](https://github.com/eliottcassidy2000/math/blob/8942d70b078a0381825ac559962b94e9afa5c7aa/research/littlewood-gilbreath-cap-four-through-nine-sharp-prime-run-staircase.md) for the distinct higher-row problem.

## A uniform theorem at the first two caps

Let H bound the raw half-gaps in the supporting window; lengths count positive divisible output cells. The unconditional ceilings below are sharp for admissible shapes and are attained on consecutive primes conditional on Dickson.

| q | H≤q | H=q+1 | H=q+2 |
|:--|--:|--:|--:|
| q=3 | 0 | 0 | 2 |
| q=1 mod 3 | 0 | 0 | 2 |
| q=2 mod 3 | 0 | 1 | 1 |

**Proof.** Write h_i=|g_(i+1)−g_i|, so the output is |h_(i+1)−h_i|. If H≤q, no positive multiple can occur. Otherwise, at these caps, h_i lie between 0 and q+1. Every positive-q run must alternate a low and high first difference, either 0 and q or 1 and q+1; the second choice needs H=q+2.

* For 0 and q, a zero repeats the current gap, and a long jump toggles between exactly two values a,a+q (there are at most two such pairs in the allowed range, and the path stays in one pair). Hence the raw half-gaps are a substring of the period-four word a,a,a+q,a+q. Above starting prime 3 a repeated nonzero residue mod 3 on consecutive steps covers all three mark residues. If neither value is zero mod 3, the first duplicate already kills any positive output. If one value is zero, any two copies of the other, with only zeros between, also cover all three mark residues. The raw length is then at most three, giving one output. For H=q+1 the only pair is 1,q+1, so the latter option occurs precisely when q=2 mod 3. For q=3 neither pair at H=q+2 contains a zero mod 3.
* With 1 and q+1, all long jumps go between 1 and q+2. One short jump cannot get from either endpoint back to the long-jump endpoint set. Thus no long–short–long pattern is possible. For two output cells the only possible three first differences are short–long–short, forcing the raw pattern (2,1,q+2,q+1) or its reverse. More cells would force long–short–long. The half-offsets of this word are (0,2,3,q+5,2q+6); they cover mod 3 when q=2 mod 3 and miss a class otherwise. At mod 5 they already miss 1 and 4 before the two late marks; q≡1 or 4 mod 5 gives the only way the first late mark can hit one of them, and in neither case does the last hit the other. Higher primes cannot be covered by five marks, and the actual full offsets are even. The allowed word is therefore admissible.
* In the q=2 mod 3 case the one-output witness (1,q+1,q+1) is admissible: its four full offsets are even, and the half-offsets use only two classes mod 3. For a real start at 3, the initial three half-gaps are (1,1,2), whose output is 1, so the omitted small start never increases these positive bounds.

To transfer the witnesses conditionally, guard every skipped even position with its own prime greater than the span, use their CRT classes and Dickson for the marked affine forms. This is a whole-pattern conditional argument, not the unconditional subselection theorem of [Banks–Freiberg–Turnage-Butterbaugh](https://arxiv.org/abs/1311.7003).

## One more half-gap unit: H=q+3

The exact admissible ceiling at this cap is **3 for q=3**, **4 for q≡1 mod 3**, and **2 for q≡2 mod 3**. These also bound actual runs at every height. For q=3 this is the cap-six row of the census below. For q≥5 the only new pair of first-difference heights is 2 and q+2 (since q+2<2q).

For heights 0 and q, within a run the same fixed pair a,a+q repeats, so the previous argument still bounds the length by one. For heights 2 and q+2 the long jump has the unique endpoint pair 1,q+3; two long jumps cannot have just one short jump between them. The sole two-output candidate, up to reflection, is (3,1,q+3,q+1). Its half-offsets (0,3,4,q+7,2q+8) miss a mod-three class exactly when q≡2. They miss a mod-five class too: for the two late offsets to hit both missing classes 1 and 2, either q≡4 or q≡0 would be required by the first late offset, but the last offset has residue 1 or 3 in those cases.

For heights 1 and q+1 the long edges are (1,q+2) and (2,q+3). Short interior edges between two long edges stay on the lower or upper shore. The only extra endpoints are 3 and q+1, reached by one terminal short edge. Thus the six permitted labels are (1,2,3,q+1,q+2,q+3) with the rule that the two edge lengths alternate. The graph on these six named labels does not change for q≥5, and mod-three mark avoidance depends only on q mod 3. The following tiny complete table checks length through the first empty layer:
```
q mod 3        raw length                 surviving words
1                  6                      (q+1,q+2,1,2,q+3,q+2) and reverse
1                  7                      none
2                  4                      none
```
To reproduce the table, start at offset zero with residue-set {0}; append any of the six labels a, add a to the offset, and discard if the set acquires all three residues or the last edge fails the alternating rule. Using q=7 and q=5 for the two rows suffices. The length-six witness has offsets (0,q+1,2q+3,2q+4,2q+6,3q+9,4q+11). Evaluating this list at q=0,…,4 modulo 5 gives residue counts (4,4,4,4,4); at q=0,…,6 modulo 7 it gives (6,5,4,5,4,4,5). No higher prime can be covered by seven marks. Both surviving families are therefore admissible and transfer under Dickson as before. The start at 3 again cannot supply a positive-q output from its first three gaps.

## Zero-permitted and positive runs diverge

The first pair of columns are the exact admissible ceilings, imposing no height cutoff. They are unconditional for all actual starts (checking starts ≤167 separately changes no bound). The other pair are exact maximum lengths for starts ≤100,000,000.

| q | half-gap cap H | shape, zeros allowed | shape, strictly positive | actual, zeros allowed | actual, strictly positive |
|---:|---:|---:|---:|---:|---:|
| 3 | 3 | 3 | 0 | 5 | 0 |
| 3 | 4 | 10 | 0 | 7 | 0 |
| 3 | 5 | 29 | 2 | 9 | 2 |
| 3 | 6 | 30 | 3 | 10 | 3 |
| 5 | 5 | 18 | 0 | 7 | 0 |
| 5 | 6 | 18 | 1 | 7 | 1 |
| 5 | 7 | 25 | 1 | 7 | 1 |
| 5 | 8 | 31 | 2 | 7 | 2 |
| 7 | 7 | 25 | 0 | 7 | 0 |
| 7 | 8 | 31 | 0 | 7 | 0 |

For example at q=3 and H=6, the sharp zeros-allowed ceiling is **30**. Its only admissible extremal raw word up to reflection is `62343234545432123451515154512343`, span 210. The 30 cells really include **five 3s** and 25 zeros; constant zero alone does not explain this maximum. A positive-only run at the same cap has ceiling **3**, already attained on actual primes, for example over 128431 through 128473. The zeros-allowed actual maximum through the scan is ten.

## Exact algorithm and replay

The exact state is the current wheel phase and last two *integer* half-gaps, not merely their residues. At each extension compare the two consecutive absolute first differences modulo q, and in the positive model also reject equality over the integers. All states for feasible initial pairs are seeded. On the wheel through 11 the reachable graphs are acyclic for the displayed configurations; suffix length is computed by memoized recursion, with a check for a detected cycle. At each candidate length, enumerate only states with sufficiently long suffix and reject as soon as the chosen marked offsets cover an extra prime through the number of marks. No bigger prime can be covered by a word of that length. This proves exact shape ceilings, not just bounded-height ones. The separate segmented scanner retains actual prime adjacency. Its end collar exceeds the size of any first forbidden raw prefix for the table. It prints maximum, count, one start and its endpoint for each type.

```js
function catalog(H,p,positive,W=1155){
const primes=[3,5,7,11,13,17,19,23,29,31,37,41,43,47],q=primes.filter(x=>W%x===0),Q=primes.filter(x=>W%x!==0);
const allowed=Uint8Array.from({length:W},(_,i)=>+q.every(x=>i%x));
const M=H*H,D=new Int16Array(W*M);D.fill(-1);
const edges=Array.from({length:M},(_,i)=>{const a=(i/H|0)+1,b=i%H+1,h=Math.abs(a-b),E=[];
 for(let c=1;c<=H;c++){const v=Math.abs(b-c)-h;if(v%p===0&&(!positive||v!==0))E.push([c,(b-1)*H+c-1]);}return E;});
function suffix(i){if(D[i]>=0)return D[i];if(D[i]===-2)throw Error("wheel cycle");D[i]=-2;
const r=i/M|0;let n=0;for(const [c,e]of edges[i%M]){const s=(r+c)%W;if(allowed[s])n=Math.max(n,1+suffix(s*M+e));}return D[i]=n;}
const seeds=[];let h=2;for(let r=0;r<W;r++)if(allowed[r])for(let a=1;a<=H;a++)if(allowed[(r+a)%W])for(let b=1;b<=H;b++)if(allowed[(r+a+b)%W]){
const i=((r+a+b)%W)*M+(a-1)*H+b-1;seeds.push([i,a,b]);h=Math.max(h,2+suffix(i));}
for(let l=h;l>=2;l--){
const U=Q.filter(p=>p<=l+1), bit=U.map(p=>Array.from({length:p},(_,j)=>1n<<BigInt(j))),F=U.map(p=>(1n<<BigInt(p))-1n),S=new Set();
let min=Infinity,example="";
function collect(i,n,s,w,C){if(!n){S.add(w);if(s<min){min=s;example=w;}return;}const r=i/M|0;
for(const [c,e] of edges[i%M]){const t=(r+c)%W,j=t*M+e;if(!allowed[t]||D[j]<n-1)continue;
const u=s+c,Z=C.map((m,k)=>m|bit[k][u%U[k]]);if(Z.every((x,k)=>x!==F[k]))collect(j,n-1,u,w+c,Z);}}
for(const [i,a,b]of seeds)if(D[i]>=l-2)collect(i,l-2,a+b,""+a+b,bit.map((t,k)=>1n|t[a%U[k]]|t[(a+b)%U[k]]));
if(S.size)return [H,p,positive,h,l,S.size,2*min,example,[...S].sort()];
}
}

function scanOdd2(N){
const cfg=[[3,3],[3,4],[3,5],[3,6],[3,7],[5,5],[5,6],[5,7],[5,8],[7,7],[7,8],[7,9]];
const R=cfg.map(([q,H])=>[q,H, [0,0,0,0], [0,0,0,0]]), L=cfg.map(()=>[[0,0],[0,0]]);
const B=1<<20,A=new Uint8Array(B),Q=[],Z=new Int32Array(4),M=N+10000;
for(let p=3;p*p<=M;p+=2)if(Q.every(q=>p%q||q*q>p))Q.push(p);
let n=0,u=0,w=0,z=0;
for(let lo=3;lo<=M;lo+=2*B){
 const k=Math.min(B,Math.floor((M-lo)/2)+1);A.fill(0,0,k);
 for(const q of Q){if(q*q>=lo+2*k)break;let v=Math.max(q*q,Math.ceil(lo/q)*q);if(v%2===0)v+=q;for(let j=(v-lo)/2;j<k;j+=q)A[j]=1;}
 for(let j=0;j<k;j++)if(!A[j]){
 const p=lo+2*j,g=(p-u)/2;Z[n&3]=p;
 if(n>=3){
 const v=Math.abs(Math.abs(g-w)-Math.abs(w-z)),h=Math.max(g,w,z), start=Z[(n-3)&3];
 for(let i=0;i<cfg.length;i++){
  const [q,H]=cfg[i],ok=h<=H&&v%q===0;
  for(let b=0;b<2;b++){
   const s=L[i][b],r=R[i][b+2];
   if(ok&&(!b||v)){if(s[0]===0)s[1]=start;s[0]++;if(s[1]<=N){if(s[0]>r[0]){r[0]=s[0];r[1]=1;r[2]=s[1];r[3]=p;}else if(s[0]===r[0])r[1]++;}}
   else s[0]=0;
  }
 }
 }
 z=w;w=g;u=p;n++;
 }
}
return R;
}

const reference=[[3,3,false,5,5,4,16,"21212"],[3,3,true,2,2,7,6,"12"],[4,3,false,12,12,4,60,"234321234321"],[4,3,true,2,2,11,6,"12"],[5,3,false,41,31,4,198,"2343234545432123451515154512343"],[5,3,true,4,4,2,24,"2154"],[6,3,false,41,32,2,210,"62343234545432123451515154512343"],[6,3,true,5,5,6,36,"62154"],[5,5,false,21,20,2,120,"23432345454321234321"],[5,5,true,2,2,17,6,"12"],[6,5,false,21,20,4,120,"23432345454321234321"],[6,5,true,3,3,2,26,"166"],[7,5,false,27,27,8,188,"123456765432345454321234321"],[7,5,true,3,3,2,26,"166"],[8,5,false,35,33,2,302,"787878765456765432345454321234321"],[8,5,true,4,4,2,36,"6813"],[7,7,false,27,27,8,188,"123456765432345454321234321"],[7,7,true,2,2,36,6,"12"],[8,7,false,35,33,2,302,"787878765456765432345454321234321"],[8,7,true,2,2,46,6,"12"]];
for(const [H,q,pos,...rest] of reference){
 const got=catalog(H,q,pos);
 if(JSON.stringify(got.slice(3,-1))!==JSON.stringify(rest))throw Error("catalog");
}
const small=scanOdd2(167), actual=scanOdd2(100000000);
if(JSON.stringify(small)!=="[[3,3,[5,1,5,29],[0,0,0,0]],[3,4,[5,1,5,29],[0,0,0,0]],[3,5,[5,1,5,29],[0,0,0,0]],[3,6,[5,1,5,29],[0,0,0,0]],[3,7,[5,1,5,29],[0,0,0,0]],[5,5,[5,1,5,29],[0,0,0,0]],[5,6,[5,1,5,29],[0,0,0,0]],[5,7,[5,1,5,29],[0,0,0,0]],[5,8,[5,1,5,29],[0,0,0,0]],[7,7,[5,1,5,29],[0,0,0,0]],[7,8,[5,1,5,29],[0,0,0,0]],[7,9,[5,1,5,29],[0,0,0,0]]]")throw Error("small starts");
if(JSON.stringify(actual)!=="[[3,3,[5,1,5,29],[0,0,0,0]],[3,4,[7,1,55793,55843],[0,0,0,0]],[3,5,[9,2,21557,21617],[2,1738,2137,2161]],[3,6,[10,1,128939,129023],[3,531,128431,128473]],[3,7,[12,1,128939,129049],[6,3,17465821,17465893]],[5,5,[7,3,55793,55843],[0,0,0,0]],[5,6,[7,4,55793,55843],[1,6161,197,223]],[5,7,[7,4,55793,55843],[1,6161,197,223]],[5,8,[7,5,55793,55843],[2,682,27031,27067]],[7,7,[7,4,55793,55843],[0,0,0,0]],[7,8,[7,5,55793,55843],[0,0,0,0]],[7,9,[8,1,72007343,72007423],[2,777,27103,27143]]]")throw Error("actual scan");
```
