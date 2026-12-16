# Minimum composite-cover modulus versus phase density

This refines the [unrestricted product optima](https://github.com/eliottcassidy2000/math/blob/7aa42dda49f21b2e2c7e6a013bd8e46d55e38dee/research/gilbreath-composite-cover-all-prime-product-optima-and-53-trade.md) and the [maximum-prime cutoff and phase counts](https://github.com/eliottcassidy2000/math/blob/28f6f16aef2b6b96728b68b835c09ede3f405086/research/gilbreath-six-twelve-sharp-composite-cover-cutoffs.md). A smaller product does not necessarily mean a composite-cover certificate is common *after* conditioning on the same endpoint sieve. These are exact finite residue proportions, not claims about how many endpoint tuples are prime.

## Count every optimal phase, including the cases where there are many

The input labels are the five extremal 13-gap words, the three observed shorter words (in the cited order), and the two orders of the trace-alias pair. Fix the optimal prime set F in each. A solution uses one strike residue at each p∈F, keeps all marked endpoints unstruck, and strikes every required hole. The 2/3 phase is fixed by the marked endpoints. Distinct allowed choices at a prime give distinct CRT residue classes; the recurrence counts choices, not just their resulting union of struck holes.

For each prime discard residue classes striking a marked endpoint. Also discard phases at a used prime that strike no currently modeled hole **at all**; such a phase would make the prime redundant in an optimal certificate. Retain all distinct remaining residues, without ranking their cardinalities or discarding contained strike sets in unions across primes. The exact dynamic state is (next prime, uncovered hole mask); sum over all allowed phases which update that mask. The optimum counts, in order, are

    9296, 131946, 2244, 1746, 316175, 67, 230, 215, 2, 2.

For B then A at spacing 192, the two global-optimum starting residues modulo M53=3,707,948,398,815,570 are **277,183,071,286,417** and **1,839,109,557,843,217**. They differ only in their phases at 43 and 53. The smallest cutoff with any certificate is 43 and its optimum modulo M43=13,082,761,331,670,030 has seven phases. The two-point Pareto frontier is exact: allowing 47 still does not improve M43, and the global optimum is first attained under cutoff 53. This last bounded replay uses the same admissible cardinality relaxation as the product census, not the phase-count dynamic.

## Opposite rankings under uniform and endpoint-filtered sampling

Over the combined squarefree period, the ratio of unconditional cover densities (smaller modulus divided by smaller maximum prime) is

    (2/M53)/(7/M43) = 374/371.

The smaller modulus buys only about 0.8 percent more residue density, not the factor by which it shrinks the modulus. In contrast, filter the **same combined wheel** by requiring every marked endpoint to be a unit at every prime of either bank. This finite filter is independent across primes by CRT. At a prime p there are p−ν_p(E) available phases, where ν_p(E) is the number of occupied endpoint residues. On primes not in a particular certificate bank, any of those phases is compatible with that bank, so its conditional cover density is exactly its number of certificate phases divided by the product of p−ν_p(E) over its own bank.

Here the change removes 11 and 17 and adds 53, at which the available endpoint-safe phase counts are respectively 2,3,35. The conditional density ratio is therefore

    (2/7) · (2·3/35) = 12/245.

Thus the smaller maximum-prime bank gives over twenty times as many covers in the endpoint-filtered wheel, even though the smaller modulus wins slightly on the unconditioned residue space. Endpoint primality and occurrence on consecutive primes are stronger than passing either finite filter. No asymptotic frequency claim is needed for the reversal.

The two families are disjoint even on the combined modulus (each cross pair disagrees at a shared prime). Among reads of starting residues at **shared** primes, the unique minimum bank that identifies which certificate family is valid, given it is one of the two, is {31,41}. Both new phases have the pair (1,35); no old phase does. The replay checks that any other one- or two-prime set fails, so the name of the prime matters, not just how many digits are retained.

## Replay

```js
function data(w){
 let E=[0,4];for(const a of w)E.push(E.at(-1)+6*Number(a));
 let H=Array.from({length:E.at(-1)/2},(_,i)=>2*i+2).filter(x=>!E.includes(x)&&x%3!==2);
 return {E,H};
}
const W=["1121221112111","1121222121112","1212212211122","1221112111221","2211122122121","22111212","1212221","1222121"];
function join(w,x,d){let a=data(w),b=data(x);return{E:[...a.E,...b.E.map(z=>z+d)],H:[...a.H,...b.H.map(z=>z+d)]}}
const dat=[...W.map(data),join(W[6],W[7],228),join(W[7],W[6],192)];
const expected=["614889782588491410","174796395468564785370","614889782588491410","13082761331670030","174796395468564785370","200560490130","200560490130","200560490130","304250263527210","13082761331670030"];
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const all=[];for(let p=2;p<2000;p++)if(all.every(q=>p%q))all.push(p);
function cap(E,H,upper,P){
 let choice=null,best=BigInt(upper)/6n,calls=0;
 const span=Math.max(...E)-Math.min(...E),m=H.length;
 const G=all.filter(p=>p>=5&&p<=P).map(p=>{
  const bad=new Set(E.map(z=>z%p)),S=new Map();
  H.forEach((h,j)=>{const r=h%p;if(!bad.has(r))S.set(r,(S.get(r)??0)|(1<<j));});
  const opts=[...S].filter(([r,s])=>![...S.values()].some(t=>t!==s&&(s&t)===s)).sort((a,b)=>pc(b[1])-pc(a[1]));
  return {p,b:BigInt(p),opts,cap:Math.max(0,...opts.map(a=>pc(a[1])))};
 }).filter(g=>g.cap).sort((a,b)=>Math.log(a.p)/a.cap-Math.log(b.p)/b.cap);
 const val=[1n,...Array(m).fill(10n**60n)];
 const lower=Array(G.length+1);lower[G.length]=val;
 for(let i=G.length-1;i>=0;i--){const {b,cap}=G[i],L=lower[i+1];lower[i]=L.map((v,h)=>{const z=b*L[Math.max(0,h-cap)];return z<v?z:v});}
 const memo=G.map(()=>new Map()),sel=[];
 function go(i,k,c){
  if(c*lower[i][pc(k)]>=best)return;
  if(++calls>6000000)throw Error("budget");
  if(i===G.length||!k){const v=c*val[pc(k)];if(v<best){best=v;choice=sel.slice();let j=0;H.forEach((h,t)=>{if(k>>t&1){const p=large[j++];choice.push([p,h%p]);}})}return;}
  const old=memo[i].get(k);if(old!==undefined&&old<=c)return;memo[i].set(k,c);
  const {p,b,opts}=G[i],selSet=new Set();
  for(const [r,s] of opts){const hit=k&s;if(!hit||selSet.has(hit))continue;selSet.add(hit);sel.push([p,r]);go(i+1,k&~s,c*b);sel.pop();}
  go(i+1,k,c);
 }
go(0,(1<<m)-1,1n);return{cost:String(6n*best),choice,calls,span,m};
}
function solve(){
function factor(v){let F=[];for(const p of all){if(v%BigInt(p)===0n){F.push(p);v/=BigInt(p);}if(v===1n)break}if(v!==1n)throw Error("factor");return F}
function phases(E,H,F){
 const p0=F.filter(x=>x>=5);
 const G=p0.map(p=>{let l=new Map();for(let j=0;j<H.length;j++){let h=H[j]%p;if(!E.some(e=>e%p===h))l.set(h,(l.get(h)??0)|(1<<j));}return [p,[...l]];}).sort((a,b)=>a[1].length-b[1].length);
 const suffix=Array(G.length+1).fill(0);for(let i=G.length-1;i>=0;i--)suffix[i]=suffix[i+1]|G[i][1].reduce((a,[r,v])=>a|v,0);
 const C=G.map(()=>new Map());let work=0;
 function go(i,k){if(!k)return G.slice(i).reduce((a,b)=>a*BigInt(b[1].length),1n);if((k&suffix[i])!==k)return 0n;if(C[i].has(k))return C[i].get(k);work++;
 const n=G[i][1].reduce((n,[r,m])=>n+go(i+1,k&~m),0n);C[i].set(k,n);return n;
 }
 return [String(go(0,(1<<H.length)-1)),work];
}
let R=[];
for(let i=0;i<dat.length;i++){const m=BigInt(i===9?"3707948398815570":expected[i]),F=factor(m);R.push([i,String(m),F,phases(dat[i].E,dat[i].H,F)]);}
const m=String(13082761331670030n);R.push([10,m,factor(BigInt(m)),phases(dat[9].E,dat[9].H,factor(BigInt(m)))]);
return R;}const ck=x=>{if(!x)throw Error("certificate check failed")};
const R=solve();
ck(R.map(x=>x[3][0]).join()==="9296,131946,2244,1746,316175,67,230,215,2,2,7");
ck(cap(dat[9].E,dat[9].H,expected[9],47).cost===expected[9]);
ck(cap(dat[9].E,dat[9].H,expected[9],53).cost==="3707948398815570");
function phases(D,F){
 let levels=[];
 for(const p of F.filter(p=>p>=5)){
  let M=new Map();
  D.H.forEach((h,i)=>{if(!D.E.some(e=>e%p===h%p))M.set(h%p,(M.get(h%p)??0)|(1<<i));});
  levels.push([p,[...M]]);
 }
 levels.sort((a,b)=>a[1].length-b[1].length);
 let U=Array(levels.length+1).fill(0),O=[];
 for(let i=levels.length-1;i>=0;i--)U[i]=U[i+1]|levels[i][1].reduce((v,a)=>v|a[1],0);
 let dead=levels.map(()=>new Set());
 function go(i,k,trace){
  if(i===levels.length){if(k===0){O.push(trace);return true;}return false;}
  if((k&U[i])!==k||dead[i].has(k))return false;
  let active=false;const [p,B]=levels[i];
  for(const [r0,m] of B)if(go(i+1,k&~m,[...trace,[p,(p-r0)%p]]))active=true;
  if(!active)dead[i].add(k);return active;
 }
 go(0,(1<<D.H.length)-1,[[2,1],[3,1]]);return O;
}
const old=phases(dat[9],R[10][2]),now=phases(dat[9],R[9][2]);
ck(old.length===7&&now.length===2);
const common=R[10][2].filter(p=>R[9][2].includes(p));
const conflicts=old.flatMap(a=>now.map(b=>common.filter(p=>a.find(x=>x[0]===p)[1]!==b.find(x=>x[0]===p)[1])));
ck(conflicts.every(x=>x.length));
const P=[];
for(let i=0;i<common.length;i++)for(let j=i;j<common.length;j++){
 const q=[common[i],common[j]];if(conflicts.every(D=>q.some(p=>D.includes(p))))P.push(q);
}
ck(JSON.stringify(P)==="[[31,41]]");
ck([11,17,53].map(p=>p-new Set(dat[9].E.map(x=>x%p)).size).join()==="2,3,35");
console.log(R.map(x=>x[3][0]),P);

```
