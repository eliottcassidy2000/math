# One missed wheel rejection costs exactly 20 individual tests

The [79 minimal splice obstructions](https://github.com/eliottcassidy2000/math/blob/7e74e97a7547437975862a6d93c92361172781b6/research/hardy-gilbreath-eleven-individual-wheel-predicates-sharp.md) give an exact fault-tolerant version of the finite wall-free certificate. If one physical divisibility test may be erased or may miss a composite flag, the minimum is **20 tests** when tests may be repeated independently. Exactly **14** multisets attain it. Without repeats, tolerance of even one missed flag is impossible in the first-nine-cut {3,5,7} menu.

The failure model is one-sided: a genuinely rejecting test can fail to report its rejection once, or one physical read can be lost. No claim is made about reconstructing against arbitrary adversarial changes to the supplied colors.

## Exact multicover reduction

A bad prefix with obstruction mask H can be rejected despite one loss iff the selected tests contain at least two physical copies from H, counting repeats. For sufficiency it is enough to impose this on the inclusion-minimal obstruction masks. For necessity each of those masks has an actual bad splice preserving all later supplied colors. The two singleton masks are tests (cut 8, prime 5) and (cut 8, prime 7), so both must be repeated. In particular merely adding more *different* tests cannot give robustness.

At an optimum there is no reason to read any predicate three times. Encode a bank by A (read at least once) and B⊆A (read twice). On an unsaturated clause branch on adding a copy of one of its predicates. Every successful completion must make one of those additions; the dominance prune packs pairwise disjoint sets of available predicates and adds their remaining demands. The starting upper bound 22 comes from doubling the known eleven-test bank. Exact search gives 14 minimum multisets, with numbers of doubled addresses 2,3,4,5,6 occurring respectively 2,2,6,3,1 times.

One winning bank, with a superscript 2 for a repeated test:

| Cut | Testing primes |
|:---|:---|
| 1 | 3² |
| 2 | 3 |
| 3 | 3 |
| 4 | 3, 7 |
| 5 | 3², 5, 7² |
| 6 | 5 |
| 7 | 3 |
| 8 | 3, 5², 7² |
| 9 | 5, 7 |

## Exact replay

Bit 3(c−1)+j refers to cut c and prime [3,5,7][j]. The 79 integers below are the splice-complete antichain obtained by the linked independent diagonal replay.

~~~js
const H=[19075072,67125248,18886656,65541,66320,434693,33554512,33554504,33554568,9728,823296,4194304,52428800,67117568,67118153,18874505,33869857,430080,540672,66624,307200,33554944,4672,51642497,172296,16781576,557832,557632,557185,35979393,3178501,101744645,622600,2359301,2360336,1083912,1052672,8388608,19169280,67638272,67637249,6149,4368,16656,16968,667733,667784,720,50333696,67117328,49216,2102536,18878472,2240520,270528,270352,394337,67373248,16879808,16879632,16880137,266432,262672,262152,35782664,1310784,2097216,340032,330368,16945920,2099840,2098445,67641544,17072129,172289,17631232,67274752,16645,852737];
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
let best=22,sol=new Set(), seen=new Set(),nodes=0;
function walk(A,B,k){
 if(k>best)return;
 const key=A+','+B;if(seen.has(key))return;seen.add(key);nodes++;
 let todo=[];
 for(const h of H){
   const v=pc(h&A)+pc(h&B);
   if(v<2)todo.push([h&~B,2-v]);
 }
 if(!todo.length){if(k<best){best=k;sol.clear();}sol.add(key);return;}
 todo.sort((a,b)=>pc(a[0])-pc(b[0])||b[1]-a[1]);
 let used=0,lb=0;for(const [h,d] of todo)if(!(h&used)){lb+=d;used|=h;}
 if(k+lb>best)return;
 let h=todo[0][0];while(h){let x=h&-h;h^=x;if(A&x)walk(A,B|x,k+1);else walk(A|x,B,k+1);}
}
walk(0,0,0);
const ties=[...sol].map(x=>x.split(',').map(Number));
if(best!==20||sol.size!==14||nodes!==5982)throw Error("wrong multicover");
~~~

This certifies a fault budget for one finite measured-color observer. It does not supply those colors from primality or prove Gilbreath.

## Extending the menu through cut 12 removes the need for repeats

In [Hardy's wider three-prime menu](https://github.com/eliottcassidy2000/math/blob/73eeb75b30858fd54e816e585eb93191ce2b5211/research/hardy-gilbreath-eleven-individual-wheel-predicates-sharp.md#wider-menu-later-cuts-help-larger-primes-alone-do-not), the exact one-erasure minimum drops from 20 to **17 tests**. There are **105** optimal multisets; **52** have no repeated predicate at all. Thus the first 12 cuts permit distinct-test resilience with the same primes 3,5,7. The claim is specific to this menu and the supplied full off-wall color model.

The same two-cover search applies. Here 203 minimal masks from the prefix-65 upper-bound scan coincide with the 203 minimal masks from exact splices after prefix 66. Unlike the nine-cut menu, the later locations provide enough rejecting alternatives to avoid repeated measurements.

~~~js
function wider(maxCut,primes,splice) {
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=64, P=primes, actual=primePanel();

const step=(old,u)=>{const d=[u];for(let j=0;j<Math.min(old.length,64);j++)d.push(Math.abs(d[j]-old[j]));return d;};
function add(bank,m){for(const b of bank)if((b&m)===b)return;for(let j=bank.length-1;j>=0;j--)if((bank[j]&m)===m)bank.splice(j,1);bank.push(m);}
let L=new Map([["|3|0",{d:[],p:3,bad:false,M:[0n]}]]), actualD=[], peak=0, peakMasks=0, by=[];
for(let n=1;n<=(splice?66:65);n++){
 actualD=step(actualD,actual[n-1]);let next=new Map;
 for(const {d,p,bad,M} of L.values())for(let u=actualD[0]%8||8;u<=36;u+=8){
  const a=step(d,u);if(a.some((x,j)=>j&&j!==n-1&&((x-actualD[j])%8)))continue;
  let z=p+2*u,m=0n,b=bad||(n<=65&&a.at(-1)>1);
  if(n<=maxCut)for(let h=0;h<P.length;h++)if(z!==P[h]&&z%P[h]===0)m|=1n<<BigInt(P.length*(n-1)+h);
  if(n>=maxCut)z=0;
  const key=String.fromCharCode(...a)+"|"+z+"|"+Number(b);
  let v=next.get(key);if(!v){v={d:a,p:z,bad:b,M:[]};next.set(key,v);}
  for(const q of M)add(v.M,q|m);
 }
 L=next;const k=Array.from(L.values(),v=>v.M.length).reduce((a,b)=>a+b,0);peak=Math.max(peak,L.size);peakMasks=Math.max(peakMasks,k);if(n%10===0)by.push([n,L.size,k]);
}
const clauses=[];for(const v of L.values())if(v.bad&&(!splice||v.d.every((x,j)=>x===actualD[j])))for(const m of v.M)add(clauses,m);
return clauses;}
const H=wider(12,[3,5,7],false),S=wider(12,[3,5,7],true);
if(H.length!==203||S.length!==203||H.slice().sort().join()!==S.slice().sort().join())throw Error("wide splice");
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
let best=18,sol=new Set(), seen=new Set(),nodes=0;
function walk(A,B,k){
 if(k>best)return;
 const key=A+','+B;if(seen.has(key))return;seen.add(key);nodes++;
 let todo=[];
 for(const h of H){
   const v=pc(h&A)+pc(h&B);
   if(v<2)todo.push([h&~B,2-v]);
 }
 if(!todo.length){if(k<best){best=k;sol.clear();}sol.add(key);return;}
 todo.sort((a,b)=>pc(a[0])-pc(b[0])||b[1]-a[1]);
 let used=0n,lb=0;for(const [h,d] of todo)if(!(h&used)){lb+=d;used|=h;}
 if(k+lb>best)return;
 let h=todo[0][0];while(h){let x=h&-h;h^=x;if(A&x)walk(A,B|x,k+1);else walk(A|x,B,k+1);}
}
walk(0n,0n,0);
const ties=[...sol].map(x=>x.split(',').map(BigInt));
if(best!==17||sol.size!==105||ties.filter(v=>v[1]===0n).length!==52)throw Error("wide multicover");
~~~
